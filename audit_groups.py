"""Independent, offline symmetry coverage check for small catalogue sizes.

Enumerate closed face spirals, quotient by equivalent rooted spirals and
require agreement with the unoriented census before reporting coverage.
This exhaustive check can take several minutes for the larger test sizes.
"""
import argparse
from collections import Counter

from cage import CENSUS, Cage, representatives
from properties import symmetry
from spiral import triangulate

# Number of non-isomorphic graphs (d=1), House of Graphs.
# https://houseofgraphs.org/meta-directory/fullerenes
COUNTS = dict(zip(range(20, 73, 2), (
    1, 0, 1, 1, 2, 3, 6, 6, 15, 17, 40, 45, 89, 116, 199, 271,
    437, 580, 924, 1205, 1812, 2385, 3465, 4478, 6332, 8149, 11190)))


def closed_spirals(n):
    """Bit masks of pentagon positions, starting on a pentagon.

    Only rim deficits are needed during the search. Consume saturated
    corners at each end before adding the next site of the dual disk.
    """
    size = n//2 + 2
    pool = set()

    def extend(rim, pos, missing, mask):
        if missing > size-pos:
            return
        if pos == size-1:
            if len(rim) == 6-missing and max(rim) == 1:
                pool.add(mask | (missing << pos))
            return
        a, b = 0, len(rim)-1
        while a < b and rim[a] == 1:
            a += 1
        while b > a and rim[b] == 1:
            b -= 1
        if a == b:
            return
        taken = a + len(rim)-1-b
        if taken >= 4:
            return
        out = rim[a:b+1]
        out[0] -= 1
        out[-1] -= 1
        if missing and taken < 3:
            extend(out + [3-taken], pos+1, missing-1, mask | (1 << pos))
        extend(out + [4-taken], pos+1, missing, mask)

    for a in (3, 4):
        for b in (3, 4):
            extend([3, a, b], 3, 11-(a == 3)-(b == 3),
                   1 + 2*(a == 3) + 4*(b == 3))
    return pool


def equivalent(triangles, sizes):
    """Unwind the same dual from every directed pentagon start and sense."""
    step = {(a, b): c for t in triangles for a, b, c in (t, t[1:]+t[:1], t[2:]+t[:2])}
    for _ in range(2):
        for u, v in step:
            if sizes[u] != 5:
                continue
            rim = [u, v, step[v, u]]
            used = set(rim)
            mask = sum(1 << i for i, x in enumerate(rim) if sizes[x] == 5)
            while len(used) < len(sizes):
                x = step[rim[-1], rim[0]]
                if x in used:
                    break
                if sizes[x] == 5:
                    mask |= 1 << len(used)
                used.add(x)
                if len(used) == len(sizes):
                    yield mask
                    break
                while len(rim) > 2 and step[rim[0], rim[1]] == x:
                    rim.pop(0)
                while len(rim) > 2 and step[rim[-2], rim[-1]] == x:
                    rim.pop()
                rim.append(x)
        step = {(b, a): c for (a, b), c in step.items()}


def classify(triangles, sizes):
    """Construct oriented primal face cycles directly from the dual."""
    sides = {(a, b): i for i, t in enumerate(triangles)
             for a, b in zip(t, t[1:]+t[:1])}
    edges = [(i, sides[b, a]) for (a, b), i in sides.items() if a < b]
    faces = []
    while sides:
        u, v = next(iter(sides))
        face = []
        while (u, v) in sides:
            i = sides.pop((u, v))
            face.append(i)
            v = triangles[i][triangles[i].index(u)-1]
        if len(face) != sizes[u]:
            raise ValueError("Invalid dual vertex star")
        faces.append(face)
    return symmetry(Cage(len(triangles), 0, [], edges, faces, None))["point_group"]


def census(n):
    pool = closed_spirals(n)
    counts = Counter()
    while pool:
        mask = pool.pop()
        sizes = [5 if mask & (1 << i) else 6 for i in range(n//2+2)]
        tri = triangulate(sizes)
        if not tri:
            raise ValueError("Spiral did not close")
        names = set(equivalent(tri, sizes))
        if mask not in names:
            raise ValueError("Failed to recover the starting spiral")
        pool.difference_update(names)
        counts[classify(tri, sizes)] += 1
    if sum(counts.values()) != COUNTS[n]:
        raise ValueError(f"MP{n} does not match the independent graph census")
    return counts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("nodes", type=int, choices=[n for n in COUNTS if COUNTS[n]])
    n = parser.parse_args().nodes
    groups = census(n)
    print(f"MP{n}  {sum(groups.values())} graphs  {len(groups)} groups")
    print(dict(sorted(groups.items())))
    if dict(groups) != CENSUS[n] or set(groups) != set(representatives(n)):
        raise SystemExit("Catalogue differs from census")
