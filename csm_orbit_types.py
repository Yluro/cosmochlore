"""
Orbit types of the point groups in src/data/pgs.rs, for CSM_PLAN.md Phase 7.

A small numpy reference for the Phase 7 group machinery (P7.1). For each group it prints the
site-symmetry types (the Wyckoff positions of a point group): conjugacy classes of subgroups H
that are the full stabiliser of a generic point of Fix(H), with their orbit size, free
coordinates (dof) and a representative point. It then counts orbit compositions, the ways to
split each atom class into orbits of those sizes (the origin used at most once), and shows how
the D4h (x, 0, z) orbit splits under each D2d subgroup of D4h.

Usage:
    py csm_orbit_types.py [GROUP ...]

With no groups it prints D4h, D6h, Td, Oh and Ih.
"""

import sys
from functools import lru_cache
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import check_pointgroup_tables as cpt  # noqa: E402

_, ARMS, TABLES, _ = cpt.parse((ROOT / "src" / "data" / "pgs.rs").read_text(encoding="utf-8"))


class Group:
    """A pgs.rs group with the identity at index 0 and its multiplication table."""

    def __init__(self, name):
        self.name = name
        self.mats = [np.eye(3)] + ([] if name == "E" else [m for _, m in TABLES[ARMS[name]]])
        flat = np.array([m.ravel() for m in self.mats])
        n = len(self.mats)
        self.table = np.zeros((n, n), dtype=int)
        for a in range(n):
            prods = np.array([(self.mats[a] @ self.mats[b]).ravel() for b in range(n)])
            dist = np.abs(prods[:, None, :] - flat[None, :, :]).max(axis=2)
            self.table[a] = dist.argmin(axis=1)
            assert (dist.min(axis=1) < 1e-9).all(), f"{name} is not closed"
        self.inverse = [int(np.where(self.table[a] == 0)[0][0]) for a in range(n)]

    def __len__(self):
        return len(self.mats)

    def closure(self, gens):
        elems, frontier = {0}, [0]
        while frontier:
            nxt = []
            for a in frontier:
                for g in gens:
                    c = int(self.table[a, g])
                    if c not in elems:
                        elems.add(c)
                        nxt.append(c)
            frontier = nxt
        return frozenset(elems)

    def subgroups(self):
        """Every subgroup, grown one generator at a time (D2h, D4h and D6h need three)."""
        subs = {self.closure([g]) for g in range(len(self))}
        frontier = set(subs)
        while frontier:
            grown = {self.closure(list(s) + [g]) for s in frontier for g in range(len(self)) if g not in s}
            frontier = grown - subs
            subs |= frontier
        return subs

    def conjugate(self, sub, g):
        return frozenset(int(self.table[self.table[g, h], self.inverse[g]]) for h in sub)

    def projector(self, sub):
        return sum(self.mats[i] for i in sub) / len(sub)

    def stabiliser(self, x, among=None):
        among = range(len(self)) if among is None else among
        return frozenset(i for i in among if np.linalg.norm(self.mats[i] @ x - x) < 1e-7)


def site_symmetry_types(group):
    """(stabiliser, dof, orbit size, representative) per site-symmetry type, largest orbit first."""
    rng = np.random.default_rng(1)
    types, seen = [], set()
    for sub in sorted(group.subgroups(), key=len):
        if sub in seen:
            continue
        p = group.projector(sub)
        x = p @ rng.normal(size=3)
        if group.stabiliser(x) != sub:
            continue
        seen |= {group.conjugate(sub, g) for g in range(len(group))}
        types.append((sub, int(round(np.trace(p))), len(group) // len(sub), x))
    return sorted(types, key=lambda t: -t[2])


def compositions(sizes, types):
    """Ways to split each atom class into orbit sizes; the origin (dof 0) goes to one class at most."""
    free = [m for _, dof, m, _ in types if dof > 0]
    fixed = [m for _, dof, m, _ in types if dof == 0]

    @lru_cache(maxsize=None)
    def ways(n, k):
        if n == 0:
            return 1
        if n < 0 or k == len(free):
            return 0
        return sum(ways(n - j * free[k], k + 1) for j in range(n // free[k] + 1))

    total = int(np.prod([ways(s, 0) for s in sizes]))
    for f in fixed:
        for i in range(len(sizes)):
            total += int(np.prod([ways(s - f if j == i else s, 0) for j, s in enumerate(sizes)]))
    return total


def point(x):
    x = x / max(np.abs(x).max(), 1e-12)
    return "(" + ", ".join(f"{c:+.2f}" for c in x) + ")"


def d2d_splitting():
    big, small = Group("D4h"), Group("D2d")
    signature = sorted(cpt.classify(m) for m in small.mats)
    subs = [s for s in big.subgroups()
            if len(s) == len(small) and sorted(cpt.classify(big.mats[i]) for i in s) == signature]
    orbit = []
    for m in big.mats:
        y = m @ np.array([0.8, 0.0, 0.6])
        if not any(np.linalg.norm(y - o) < 1e-9 for o in orbit):
            orbit.append(y)
    where = lambda y: next(j for j, o in enumerate(orbit) if np.linalg.norm(y - o) < 1e-9)
    print(f"\nD4h orbit of (x, 0, z): {len(orbit)} points. D2d subgroups of D4h: {len(subs)}")
    for s in subs:
        normals = [point(np.linalg.svd(big.mats[i] - np.eye(3))[2][0]) for i in s
                   if np.isclose(np.linalg.det(big.mats[i]), -1) and np.isclose(np.trace(big.mats[i]), 1)]
        print(f"  D2d with mirror normals {', '.join(normals)}:")
        left = list(range(len(orbit)))
        while left:
            k = left[0]
            orb = sorted({where(big.mats[g] @ orbit[k]) for g in s})
            dof = int(round(np.trace(big.projector(big.stabiliser(orbit[k], s)))))
            print(f"    orbit of {len(orb)}, dof {dof}: " + " ".join(point(orbit[j]) for j in orb))
            left = [j for j in left if j not in orb]


def main():
    names = sys.argv[1:] or ["D4h", "D6h", "Td", "Oh", "Ih"]
    types = {}
    for name in names:
        group = Group(name)
        types[name] = site_symmetry_types(group)
        print(f"\n{name} (order {len(group)}): {len(types[name])} site-symmetry types")
        for sub, dof, size, x in types[name]:
            print(f"  orbit {size:3d}  dof {dof}  |stabiliser| {len(sub):3d}  {point(x)}")

    if not sys.argv[1:]:
        print("\nOrbit compositions per atom-class sizes:")
        for name, sizes in [("D4h", [16]), ("D4h", [8, 4, 4]), ("Oh", [92]), ("Ih", [92]),
                            ("Ih", [55]), ("Td", [5, 12])]:
            print(f"  {name:3s} {sizes}: {compositions(sizes, types[name])}")
        d2d_splitting()


if __name__ == "__main__":
    main()
