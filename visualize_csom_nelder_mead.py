"""
Animate the csom Nelder-Mead refinement: the structure turning into the frame of a point group
while its deviation from that group falls.

Replays src/csom/optimize.rs in numpy: every seed of seeding.rs (read through
visualize_csom_seeds.py) is refined with argmin 0.11's NelderMead exactly as
refine_axis_from_seed configures it (simplex x0 + 0.1 e_i; alpha 1, gamma 2, rho 0.5, sigma 0.5;
stopped once the standard deviation of the four simplex costs is below --tolerance, or after
--iterations), the cost being deviation::point_group_dev of the structure rotated by the
rotation vector (through visualize_csom_landscape.py). The animated run is the winning seed,
the one csom reports, unless --seed picks another (seed 0 starts from the input orientation).

One step per iteration, the structure turned smoothly from one best vertex to the next:
  * left: the structure in the measuring frame, where the group's symmetry elements stay put
    (its highest-order axes dashed, the other axes dotted, its mirror planes for a group with no
    axis). The small dots are the structure's images under every operation of the group: the
    deviation measures how far they sit from the atoms, and they close onto them as the search
    converges;
  * top right: the best deviation of every seed per iteration (grey) and of the animated one;
  * middle right: the convergence test, the spread of the simplex costs against --tolerance,
    and the simplex size (largest vertex distance from the best one, in rad);
  * bottom right: the simplex in rotation-vector space, re-zoomed each frame, best vertex green.

Usage:
    py visualize_csom_nelder_mead.py                                   # tests/FeHS.xyz vs Oh
    py visualize_csom_nelder_mead.py tests/FeHS.xyz --pg D4h --save FeHS_D4h_nelder_mead.gif
    py visualize_csom_nelder_mead.py tests/FeHS.xyz --seed 0 --save FeHS_Oh_seed0.gif
"""

import argparse
import math
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D
from PIL import Image

from visualize_csom_landscape import (DEFAULT_XYZ, ELEMENT_COLOURS, assignment_groups,
                                      operation_deviation, prepare, read_xyz, strip_label)
from visualize_csom_seeds import read_point_group, rodrigues, seed_rotation_vectors

RANK_COLOURS = ["#1b9e77", "#7570b3", "#e6ab02", "#d95f02"]  # simplex vertices, best to worst
HIGHLIGHT = "#d95f02"


# --- The search, as csom::optimize runs it --------------------------------------------------

def sequential_sum(values):
    """Left-to-right float sum, as Rust's Iterator::sum adds (Python's sum compensates)."""
    total = 0.0
    for v in values:
        total += v
    return total


class Problem:
    """optimize::OrientationProblem: the structure, its assignment groups and the operations."""

    def __init__(self, points, groups, pinned, ops):
        self.points, self.groups, self.pinned = points, groups, pinned
        self.ops = np.array(ops)
        self.evaluations = 0

    def rotated(self, v):
        return self.points @ rodrigues(np.asarray(v)).T

    def images(self, rotated):
        """The image of `rotated` under every operation, shape (operations, atoms, 3)."""
        return np.einsum("oij,nj->oni", self.ops, rotated)

    def cost(self, v):
        """optimize::orientation_cost with deviation::point_group_dev."""
        self.evaluations += 1
        rotated = self.rotated(v)
        devs = [operation_deviation(rotated, image, self.groups, self.pinned)
                for image in self.images(rotated)]
        return sequential_sum(devs) / len(devs)


def cost_spread(params):
    """NelderMead::terminate: the sample standard deviation of the simplex costs."""
    costs = [c for _, c in params]
    mean = sequential_sum(costs) / len(costs)
    return math.sqrt(1.0 / (len(costs) - 1) * sequential_sum((c - mean) ** 2 for c in costs))


def nelder_mead(cost, x0, max_iters, tolerance):
    """argmin 0.11's NelderMead driven by its Executor, as refine_axis_from_seed sets it up.
    Returns one (simplex, action) per state, the start included: the simplex as (vertex, cost)
    pairs sorted best first, the action the iteration took to reach it."""
    alpha, gamma, rho, sigma = 1.0, 2.0, 0.5, 0.5
    by_cost = lambda pc: pc[1]  # list.sort is stable, like Rust's sort_by
    params = sorted(((p, cost(p)) for p in [x0] + [x0 + 0.1 * e for e in np.eye(3)]), key=by_cost)
    history = [(params, "start")]

    while len(history) - 1 < max_iters and cost_spread(params) >= tolerance:
        params = list(params)
        centroid = params[0][0]
        for p, _ in params[1:-1]:
            centroid = centroid + p
        centroid = centroid * (1.0 / (len(params) - 1))
        best, second_worst, worst = params[0], params[-2], params[-1]

        xr = centroid + (centroid - worst[0]) * alpha
        cr = cost(xr)
        if best[1] <= cr < second_worst[1]:
            params[-1], action = (xr, cr), "reflection"
        elif cr < best[1]:
            xe = centroid + (xr - centroid) * gamma
            ce = cost(xe)
            params[-1], action = ((xe, ce) if ce < cr else (xr, cr)), "expansion"
        else:
            outside = cr < worst[1]
            xc = centroid + ((xr if outside else worst[0]) - centroid) * rho
            cc = cost(xc)
            if (cc <= cr) if outside else (cc < worst[1]):
                params[-1] = (xc, cc)
                action = "outside contraction" if outside else "inside contraction"
            else:
                x_best = best[0]
                params = [best] + [(q, cost(q)) for q in
                                   (x_best + (p - x_best) * sigma for p, _ in params[1:])]
                action = "shrink"
        params.sort(key=by_cost)
        history.append((params, action))
    return history


def best_of(history):
    """IterState's best parameter: replaced only by a strictly lower cost."""
    best = (None, math.inf)
    for params, _ in history:
        if params[0][1] < best[1]:
            best = params[0]
    return best


def search(problem, seeds, max_iters, tolerance):
    """optimize::search_best_axis. Returns every seed's history and the winner's index."""
    histories, winner, winner_cost = [], None, math.inf
    for i, seed in enumerate(seeds):
        history = nelder_mead(problem.cost, np.asarray(seed, dtype=float), max_iters, tolerance)
        histories.append(history)
        cost = best_of(history)[1]
        if winner is None or cost < winner_cost:
            winner, winner_cost = i, cost
    return histories, winner


# --- What the frames show -------------------------------------------------------------------

def log_map(r):
    """The rotation vector of rotation matrix `r` (small and moderate angles)."""
    angle = math.acos(max(-1.0, min(1.0, (np.trace(r) - 1) / 2)))
    if angle < 1e-12:
        return np.zeros(3)
    axis = np.array([r[2, 1] - r[1, 2], r[0, 2] - r[2, 0], r[1, 0] - r[0, 1]])
    return axis / (2 * math.sin(angle)) * angle


def rotation_axes(ops):
    """Every proper rotation axis of the group as (unit axis, highest order about it)."""
    axes = []
    for m in map(np.asarray, ops):
        angle = math.acos(max(-1.0, min(1.0, (np.trace(m) - 1) / 2)))
        if np.linalg.det(m) < 0 or angle < 1e-6:
            continue
        w, vecs = np.linalg.eig(m)
        axis = np.real(vecs[:, np.argmin(np.abs(w - 1))])
        axis /= np.linalg.norm(axis)
        order = round(2 * math.pi / angle)
        for k, (a, n) in enumerate(axes):
            if abs(a @ axis) > 1 - 1e-6:
                axes[k] = (a, max(n, order))
                break
        else:
            axes.append((axis, order))
    return axes


def mirror_normals(ops):
    """The unit normals of the group's mirror planes."""
    normals = []
    for m in map(np.asarray, ops):
        if np.linalg.det(m) < 0 and abs(np.trace(m) - 1) < 1e-6:
            w, vecs = np.linalg.eig(m)
            normals.append(np.real(vecs[:, np.argmin(np.abs(w + 1))]))
    return normals


def bonds(points, pinned):
    """Centre-to-ligand sticks, or, without a centre, every pair within 1.25 times the
    shortest interatomic distance."""
    if pinned:
        return [(0, i) for i in range(1, len(points))]
    d = np.linalg.norm(points[:, None] - points[None], axis=-1)
    cutoff = 1.25 * d[np.triu_indices(len(points), 1)].min()
    return [(i, j) for i in range(len(points)) for j in range(i + 1, len(points)) if d[i, j] < cutoff]


def element_colours(elements):
    fallback = {}
    return [ELEMENT_COLOURS.get(e) or fallback.setdefault(e, plt.cm.tab10(len(fallback) % 10))
            for e in elements]


def frame_schedule(history, hold_start, hold_end, max_substeps, degrees_per_substep):
    """(iteration, t) per frame: each iteration gets up to `max_substeps` frames, enough for
    the best orientation to turn at most `degrees_per_substep` per frame, t running to 1."""
    frames = [(0, 1.0)] * hold_start
    for i in range(1, len(history)):
        r0, r1 = (rodrigues(history[j][0][0][0]) for j in (i - 1, i))
        turn = math.degrees(np.linalg.norm(log_map(r0.T @ r1)))
        n = max(1, min(max_substeps, math.ceil(turn / degrees_per_substep)))
        frames += [(i, (k + 1) / n) for k in range(n)]
    return frames + [(len(history) - 1, 1.0)] * hold_end


class Animation:
    """The figure and the drawing of each frame."""

    def __init__(self, problem, elements, histories, shown, pg, name, tolerance, frames):
        self.problem, self.histories, self.shown = problem, histories, shown
        self.history = histories[shown]
        self.pg, self.tolerance, self.frames = pg, tolerance, frames
        self.colours = element_colours(elements)
        pinned = problem.pinned
        self.sizes = [420 if pinned and i == 0 else 240 for i in range(len(elements))]
        self.bonds = bonds(problem.points, pinned)
        axes = rotation_axes(problem.ops)
        top = max((n for _, n in axes), default=0)
        self.axes = [(a, n, n == top) for a, n in axes]
        self.mirrors = [] if axes else mirror_normals(problem.ops)
        self.rotations = [rodrigues(params[0][0]) for params, _ in self.history]
        self.final = best_of(self.history)[1]
        self.rank_handles = [Line2D([], [], ls="", marker="o", color=c, mec="k", mew=0.5,
                                    label=label)
                             for c, label in zip(RANK_COLOURS, ["best", "2nd", "3rd", "worst"])]

        self.fig = plt.figure(figsize=(12.8, 7.2), dpi=100)
        grid = self.fig.add_gridspec(3, 2, width_ratios=[1.3, 1], height_ratios=[1, 0.8, 1.45],
                                     left=0.0, right=0.96, top=0.9, bottom=0.03, hspace=0.32,
                                     wspace=0.12)
        self.ax_mol = self.fig.add_subplot(grid[:, 0], projection="3d")
        self.ax_cost = self.fig.add_subplot(grid[0, 1])
        self.ax_conv = self.fig.add_subplot(grid[1, 1], sharex=self.ax_cost)
        self.ax_simplex = self.fig.add_subplot(grid[2, 1], projection="3d")
        self.fig.suptitle(f"csom {name} against {pg}: Nelder-Mead refinement of seed {shown} "
                          f"of {len(histories)}", fontsize=14)
        self.setup_curves()

    def setup_curves(self):
        """The two iteration plots: fixed axes, curves filled in frame by frame."""
        longest = max(len(h) for h in self.histories)
        for history in self.histories:
            self.ax_cost.plot([p[0][1] for p, _ in history], color="0.6", lw=0.6, alpha=0.5)
        self.cost_line, = self.ax_cost.plot([], [], color=HIGHLIGHT, lw=2)
        self.cost_dot, = self.ax_cost.plot([], [], "o", color=HIGHLIGHT, ms=6)
        self.ax_cost.axhline(self.final, color="k", ls="--", lw=0.8)
        self.ax_cost.text(longest - 1, self.final, f"{self.final:.3f} ", ha="right", va="bottom",
                          fontsize=9)
        top = max(h[0][0][0][1] for h in self.histories)
        self.ax_cost.set_ylim(0, 1.05 * top)
        self.ax_cost.set_xlim(0, longest - 1)
        self.ax_cost.set_ylabel(f"S({self.pg}), best vertex")
        self.ax_cost.set_title("deviation (grey: the other seeds)", fontsize=10)
        self.ax_cost.tick_params(labelbottom=False)

        self.spread = np.array([cost_spread(p) for p, _ in self.history])
        self.size = np.array([max(np.linalg.norm(q - p[0][0]) for q, _ in p[1:])
                              for p, _ in self.history])
        self.spread_line, = self.ax_conv.semilogy([], [], color=HIGHLIGHT, lw=1.6,
                                                  label="spread of the simplex costs")
        self.size_line, = self.ax_conv.semilogy([], [], color="#7570b3", lw=1.6,
                                                label="simplex size (rad)")
        low = min(self.spread[self.spread > 0].min(), self.size.min(), self.tolerance)
        high = max(self.spread.max(), self.size.max())
        self.ax_conv.set_ylim(low / 3, high * 3)  # before axhline, which would autoscale
        self.ax_conv.axhline(self.tolerance, color="k", ls="--", lw=0.8)
        self.ax_conv.text(0.5, self.tolerance, " tolerance", va="bottom", fontsize=9)
        self.ax_conv.set_xlabel("iteration")
        self.ax_conv.set_title("convergence", fontsize=10)
        self.ax_conv.legend(loc="upper right", fontsize=8, frameon=False)

    def draw(self, frame):
        iteration, t = self.frames[frame]
        params, action = self.history[iteration]
        r_prev = self.rotations[max(iteration - 1, 0)]
        rotation = r_prev @ rodrigues(t * log_map(r_prev.T @ self.rotations[iteration]))
        self.draw_structure(self.problem.points @ rotation.T, iteration, params[0][1], action)

        x = np.arange(iteration + 1)
        self.cost_line.set_data(x, [p[0][1] for p, _ in self.history[:iteration + 1]])
        self.cost_dot.set_data([iteration], [params[0][1]])
        self.spread_line.set_data(x, np.maximum(self.spread[:iteration + 1], 1e-300))
        self.size_line.set_data(x, self.size[:iteration + 1])
        self.draw_simplex(params, action)

    def draw_structure(self, rotated, iteration, cost, action):
        ax = self.ax_mol
        ax.cla()
        ax.computed_zorder = False
        reach = 1.05 * np.abs(rotated).max() + 0.25
        for axis, order, top in self.axes:
            ends = np.array([-reach * axis, reach * axis])
            ax.plot(*ends.T, ls="--" if top else ":", lw=1.3 if top else 0.8,
                    color="0.35" if top else "0.7")
            if top:
                ax.text(*(1.08 * reach * axis), f"C{order}", color="0.3", fontsize=10,
                        ha="center", va="center")
        for normal in self.mirrors:
            u = np.cross(normal, [1.0, 0.0, 0.0] if abs(normal[0]) < 0.9 else [0.0, 1.0, 0.0])
            u /= np.linalg.norm(u)
            w = np.cross(normal, u)
            s, c = np.meshgrid([-reach, reach], [-reach, reach])
            ax.plot_surface(*(s[..., None] * u + c[..., None] * w).transpose(2, 0, 1),
                            color="#7570b3", alpha=0.12, linewidth=0)

        images = self.problem.images(rotated)
        ax.scatter(*images.reshape(-1, 3).T, s=14, c=self.colours * len(images), alpha=0.35,
                   linewidths=0, depthshade=False)
        for i, j in self.bonds:
            ax.plot(*rotated[[i, j]].T, color="0.45", lw=3.5, solid_capstyle="round")
        ax.scatter(*rotated.T, s=self.sizes, c=self.colours, edgecolors="k", linewidths=0.7,
                   alpha=1.0, depthshade=True)

        lim = 0.8 * reach
        ax.set(xlim=(-lim, lim), ylim=(-lim, lim), zlim=(-lim, lim))
        ax.set_box_aspect((1, 1, 1), zoom=1.25)
        ax.view_init(elev=16, azim=-56)
        ax.set_axis_off()
        ax.text2D(0.04, 0.95, f"S({self.pg}) = {cost:.3f}", transform=ax.transAxes, fontsize=18,
                  weight="bold")
        ax.text2D(0.04, 0.905, f"iteration {iteration} of {len(self.history) - 1}   {action}",
                  transform=ax.transAxes, fontsize=11, color="0.3")
        ax.text2D(0.04, 0.05, "dots: the structure's image under each operation of the group",
                  transform=ax.transAxes, fontsize=9, color="0.4")

    def draw_simplex(self, params, action):
        ax = self.ax_simplex
        ax.cla()
        vertices = np.array([p for p, _ in params])
        centre = vertices.mean(axis=0)
        half = 1.25 * np.linalg.norm(vertices - centre, axis=1).max()
        for i in range(4):
            for j in range(i + 1, 4):
                ax.plot(*vertices[[i, j]].T, color="0.4", lw=1)
        ax.scatter(*vertices.T, c=RANK_COLOURS, s=40, depthshade=False, edgecolors="k",
                   linewidths=0.5)
        ax.set(xlim=(centre[0] - half, centre[0] + half), ylim=(centre[1] - half, centre[1] + half),
               zlim=(centre[2] - half, centre[2] + half))
        ax.set_box_aspect((1, 1, 1), zoom=1.05)
        ax.set_xticks([]), ax.set_yticks([]), ax.set_zticks([])
        ax.set_xlabel("$v_x$", labelpad=-12), ax.set_ylabel("$v_y$", labelpad=-12)
        ax.set_zlabel("$v_z$", labelpad=-12)
        ax.view_init(elev=22, azim=-60)
        ax.text2D(0.5, 0.97, f"simplex in rotation-vector space: {action}", ha="center",
                  transform=ax.transAxes, fontsize=10)
        ax.text2D(0.5, 0.9, f"box width {2 * half:.1e} rad", ha="center", color="0.4",
                  transform=ax.transAxes, fontsize=9)
        ax.legend(handles=self.rank_handles, loc="center left", bbox_to_anchor=(0.0, 0.45),
                  fontsize=8, frameon=False, handletextpad=0.2)


def to_palette(frame, entries):
    """`frame` as a palette image, each pixel the exactly nearest of `entries` (Pillow's own
    lookup is coarse enough to send white to a near-white entry)."""
    packed = (frame[..., 0].astype(np.int32) << 16) | (frame[..., 1].astype(np.int32) << 8) \
        | frame[..., 2]
    colours, inverse = np.unique(packed.ravel(), return_inverse=True)
    rgb = np.stack([colours >> 16, (colours >> 8) & 255, colours & 255], axis=1).astype(float)
    nearest = np.argmin(np.sum((rgb[:, None] - entries[None]) ** 2, axis=-1), axis=1)
    image = Image.fromarray(nearest[inverse].reshape(frame.shape[:2]).astype(np.uint8))
    image.putpalette(entries.astype(np.uint8).ravel().tolist())
    return image


def save_gif(animation, path, fps):
    """Writes every frame to `path` with one palette for all of them: a median cut of a sample
    of the frames, with the figure's key colours snapped in exactly (Pillow's own per-frame
    palettes drop the colours of small marks)."""
    canvas = animation.fig.canvas
    frames = []
    for i in range(len(animation.frames)):
        animation.draw(i)
        canvas.draw()
        frames.append(np.asarray(canvas.buffer_rgba())[..., :3].copy())
    key = ["#ffffff", "#000000", HIGHLIGHT, "#7570b3"] + RANK_COLOURS + animation.colours
    stripes = np.round(np.array([to_rgb(c) for c in key]) * 255)
    swatch = np.repeat(stripes, -(-frames[0].shape[1] // len(key)), axis=0)[:frames[0].shape[1]]
    sample = np.concatenate(frames[::max(1, len(frames) // 8)] + [np.tile(swatch, (60, 1, 1))])
    cut = Image.fromarray(sample.astype(np.uint8)).quantize(256, Image.Quantize.MEDIANCUT)
    entries = np.array(cut.getpalette(), dtype=float).reshape(-1, 3)
    free = np.ones(len(entries), dtype=bool)
    for colour in stripes:
        nearest = np.flatnonzero(free)[np.argmin(np.sum((entries[free] - colour) ** 2, axis=1))]
        entries[nearest], free[nearest] = colour, False
    images = [to_palette(f, entries) for f in frames]
    images[0].save(path, save_all=True, append_images=images[1:], duration=round(1000 / fps),
                   loop=0)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("xyz", nargs="?", default=str(DEFAULT_XYZ))
    parser.add_argument("--pg", default="Oh", help="point group (default Oh)")
    parser.add_argument("--nc", action="store_true", help="no centre: centre on the centroid")
    parser.add_argument("--ignore", action="store_true", help="assign atoms regardless of labels")
    parser.add_argument("--seeds", type=int, default=20, help="csom --seeds (default 20)")
    parser.add_argument("--iterations", type=int, default=200, help="csom --iterations")
    parser.add_argument("--tolerance", type=float, default=1e-6, help="csom --tolerance")
    parser.add_argument("--seed", type=int, help="seed to animate (default: the winner)")
    parser.add_argument("--fps", type=int, default=12)
    parser.add_argument("--save", help="write the animation to this .gif instead of showing it")
    args = parser.parse_args()

    labels, coords = read_xyz(args.xyz)
    pinned = not args.nc
    ops = read_point_group(args.pg)
    problem = Problem(prepare(coords, pinned), assignment_groups(labels, pinned, args.ignore),
                      pinned, ops)
    seeds = [v for _, _, v in seed_rotation_vectors(args.seeds, ops)[0]]
    histories, winner = search(problem, seeds, args.iterations, args.tolerance)
    shown = winner if args.seed is None else args.seed
    if not 0 <= shown < len(seeds):
        raise SystemExit(f"--seed: {args.pg} has seeds 0 to {len(seeds) - 1}")
    history = histories[shown]
    print(f"{args.pg}: {len(seeds)} seeds, winner {winner} with "
          f"S = {best_of(histories[winner])[1]:.3f}; seed {shown} goes from {history[0][0][0][1]:.3f} to {best_of(history)[1]:.3f} "
          f"in {len(history) - 1} iterations")

    frames = frame_schedule(history, hold_start=args.fps, hold_end=3 * args.fps, max_substeps=4,
                            degrees_per_substep=2.5)
    name = Path(args.xyz).stem
    animation = Animation(problem, [strip_label(l) for l in labels], histories, shown, args.pg,
                          name, args.tolerance, frames)
    if args.save:
        save_gif(animation, args.save, args.fps)
        print(f"wrote {args.save} ({len(frames)} frames)")
    else:
        movie = FuncAnimation(animation.fig, animation.draw, frames=len(frames),
                              interval=1000 / args.fps)
        plt.show()


if __name__ == "__main__":
    main()
