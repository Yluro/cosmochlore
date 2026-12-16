"""
Graph-first CSM for multi-generator point groups: the CSM_PLAN.md Phase 7 path A prototype.

A small numpy/scipy reference for Phase 7. For a structure with a bond graph it enumerates every
homomorphism sigma: G -> Aut(graph), where g carries atom k onto atom sigma(g)(k), keeps one per
class of sigma o (conjugation by h in G), optimises the rotation R of the pgs.rs frame for each,
and reports

    CSM(G) = min over sigma, R of 100 * (1 - f / (|G| A)),
    f      = sum_g tr(R g^T R^T X_g),  X_g = sum_k q_{sigma(g)(k)} q_k^T.

It checks that this equals 100 * sum_k |q_k - p_k|^2 / A for the fold/unfold nearest structure p.
The rotation search (BFGS from 13 seeds) has no global certificate, so values are best found.
The structures are benzene and phenol, ideal and with 0.05 A Gaussian noise (fixed seeds); they
are the fixtures of CSM_PLAN.md P7.7.

Needs numpy and scipy.

Usage:
    py csm_graph_reference.py [--xyz DIR]

--xyz writes the noisy structures to DIR as .xyz files.
"""

import argparse
import itertools
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import check_pointgroup_tables as cpt  # noqa: E402

_, ARMS, TABLES, _ = cpt.parse((ROOT / "src" / "data" / "pgs.rs").read_text(encoding="utf-8"))


def group(name):
    """The pgs.rs matrices with the identity first."""
    return [np.eye(3)] + ([] if name == "E" else [m for _, m in TABLES[ARMS[name]]])


def mult_table(mats):
    n = len(mats)
    t = np.zeros((n, n), dtype=int)
    for a in range(n):
        for b in range(n):
            p = mats[a] @ mats[b]
            t[a, b] = next(i for i, m in enumerate(mats) if np.abs(m - p).max() < 1e-9)
    return t


def closure(t, gens):
    s, frontier = {0}, [0]
    while frontier:
        nxt = []
        for a in frontier:
            for g in gens:
                c = int(t[a, g])
                if c not in s:
                    s.add(c)
                    nxt.append(c)
        frontier = nxt
    return s


def element_order(t, g):
    x, k = g, 1
    while x != 0:
        x, k = int(t[x, g]), k + 1
    return k


def generators(t):
    """Greedy generating set: elements of maximal order first."""
    gens, span = [], {0}
    for g in sorted(range(len(t)), key=lambda g: -element_order(t, g)):
        if g not in span:
            gens.append(g)
            span = closure(t, gens)
            if len(span) == len(t):
                break
    return gens


def automorphisms(labels, edges):
    """Every label- and bond-preserving permutation, by plain backtracking."""
    n = len(labels)
    adj = np.zeros((n, n), dtype=bool)
    for i, j in edges:
        adj[i, j] = adj[j, i] = True
    out, perm, used = [], [], [False] * n

    def extend(k):
        if k == n:
            out.append(tuple(perm))
            return
        for c in range(n):
            if used[c] or labels[c] != labels[k] or adj[c].sum() != adj[k].sum():
                continue
            if any(adj[k, j] != adj[c, perm[j]] for j in range(k)):
                continue
            used[c] = True
            perm.append(c)
            extend(k + 1)
            perm.pop()
            used[c] = False

    extend(0)
    return out


def homomorphisms(t, gens, auts):
    """Every sigma with sigma(gh) = sigma(g) o sigma(h), as an array indexed by group element."""
    n, auts = len(t), [np.array(a) for a in auts]
    homs = []
    for images in itertools.product(range(len(auts)), repeat=len(gens)):
        sig = [None] * n
        sig[0] = np.arange(len(auts[0]))
        frontier, ok = [0], True
        while frontier and ok:
            nxt = []
            for a in frontier:
                for g, im in zip(gens, images):
                    c, val = int(t[a, g]), sig[a][auts[im]]
                    if sig[c] is None:
                        sig[c] = val
                        nxt.append(c)
                    elif not np.array_equal(sig[c], val):
                        ok = False
                        break
                if not ok:
                    break
            frontier = nxt
        if ok and all(np.array_equal(sig[t[a, b]], sig[a][sig[b]]) for a in range(n) for b in range(n)):
            homs.append(np.array(sig))
    return homs


def conjugacy_representatives(t, homs):
    """One sigma per class of sigma o c_h, h in G: they give the same CSM with R -> R h."""
    n = len(t)
    inv = [int(np.where(t[a] == 0)[0][0]) for a in range(n)]
    seen, reps = set(), []
    for s in homs:
        if tuple(s.ravel()) in seen:
            continue
        reps.append(s)
        for h in range(n):
            seen.add(tuple(np.array([s[t[t[h, g], inv[h]]] for g in range(n)]).ravel()))
    return reps


def csm_fixed_sigma(q, mats, sig, seeds):
    """Best CSM over R for one sigma, checked against the explicit nearest structure."""
    a = (q * q).sum()
    xs = [q[s].T @ q for s in sig]

    def f(rv):
        r = Rotation.from_rotvec(rv).as_matrix()
        return -sum(np.trace(r @ m.T @ r.T @ x) for m, x in zip(mats, xs))

    best = min((minimize(f, s, method="BFGS") for s in seeds), key=lambda res: res.fun)
    r = Rotation.from_rotvec(best.x).as_matrix()
    p = sum(q[s] @ (r @ m @ r.T) for m, s in zip(mats, sig)) / len(mats)
    overlap = 100 * (1 + best.fun / (len(mats) * a))
    distance = 100 * ((q - p) ** 2).sum() / a
    assert abs(overlap - distance) < 1e-8, (overlap, distance)
    return max(0.0, overlap)


def benzene(noise, seed):
    rng = np.random.default_rng(seed)
    ring = [(np.cos(k * np.pi / 3), np.sin(k * np.pi / 3), 0.0) for k in range(6)]
    x = np.array([[1.39 * c for c in p] for p in ring] + [[2.47 * c for c in p] for p in ring])
    x = x + noise * rng.normal(size=x.shape)
    edges = [(k, (k + 1) % 6) for k in range(6)] + [(k, k + 6) for k in range(6)]
    return x, ["C"] * 6 + ["H"] * 6, edges


def phenol(noise, seed):
    x, labels, edges = benzene(0.0, 0)
    x = np.vstack([x, [3.05, 0.92, 0.0]])
    x[6] = (2.75, 0.0, 0.0)
    labels = labels[:6] + ["O"] + labels[7:] + ["H"]
    rng = np.random.default_rng(seed)
    return x + noise * rng.normal(size=x.shape), labels, edges + [(6, 12)]


def write_xyz(path, x, labels, comment):
    lines = [str(len(x)), comment] + [f"{e:2s} {p[0]:14.8f} {p[1]:14.8f} {p[2]:14.8f}"
                                       for e, p in zip(labels, x)]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def run(title, x, labels, edges, names):
    q = x - x.mean(axis=0)
    auts = automorphisms(labels, edges)
    print(f"\n{title}: {len(x)} atoms, |Aut(graph)| = {len(auts)}")
    rng = np.random.default_rng(7)
    seeds = [Rotation.random(random_state=rng).as_rotvec() for _ in range(12)] + [np.zeros(3)]
    for name in names:
        mats = group(name)
        t = mult_table(mats)
        homs = homomorphisms(t, generators(t), auts)
        reps = conjugacy_representatives(t, homs)
        best = min(csm_fixed_sigma(q, mats, s, seeds) for s in reps)
        print(f"  {name:4s} |G| {len(mats):3d}  homomorphisms {len(homs):4d}  classes {len(reps):4d}"
              f"  CSM {best:9.5f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[1])
    parser.add_argument("--xyz", type=Path, help="write the noisy structures here")
    args = parser.parse_args()

    structures = {"benzene_noise05": benzene(0.05, 3), "phenol_noise05": phenol(0.05, 3)}
    if args.xyz:
        args.xyz.mkdir(parents=True, exist_ok=True)
        for stem, (x, labels, _) in structures.items():
            write_xyz(args.xyz / f"{stem}.xyz", x, labels, f"{stem}: csm_graph_reference.py")

    names = ["Cs", "Ci", "C2", "C2v", "C3", "C6", "D2h", "D3h", "C6v", "D6", "D6h", "Td", "Oh"]
    run("benzene, ideal", *benzene(0.0, 0), names)
    run("benzene, 0.05 A noise", *structures["benzene_noise05"], names)
    run("phenol, 0.05 A noise", *structures["phenol_noise05"],
        ["Cs", "C2", "C2v", "D2h", "C3v", "C6v", "D6h"])


if __name__ == "__main__":
    main()
