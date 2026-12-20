"""Symmetry of the ideal cage and geometry of individual configurations."""
from collections import Counter

import numpy as np


def automorphisms(cage, with_orientation=False):
    """Map one oriented face to all possible images in the spherical map.

    On a 3-connected planar graph cyclic orders are unique up to global reversal.
    A directed edge and a choice of handedness therefore force the entire map.
    """
    turn, reverse = {}, {}
    counts = Counter(map(len, cage.faces))
    k = min(counts, key=lambda size: size*counts[size])
    candidates = [f for f in cage.faces if len(f) == k]
    for face in cage.faces:
        for i, u in enumerate(face):
            a, b = face[i-1], face[(i+1) % len(face)]
            turn[u, a], reverse[u, b] = b, a

    def extend(x, y, target):
        u, v = candidates[0][:2]
        image = [-1]*cage.n
        image[u], image[v] = x, y
        todo = [(u, v), (v, u)]
        while todo:
            i, a = todo.pop()
            j, b = image[i], image[a]
            for _ in range(2):  # the two other neighbours of a cubic vertex
                a, b = turn[i, a], target[j, b]
                if image[a] < 0:
                    image[a] = b
                    todo.append((a, i))
                elif image[a] != b:
                    return None
        return tuple(image) if len(set(image)) == cage.n else None

    for f in candidates:
        for i, x in enumerate(f):
            for y, target in ((f[(i+1) % k], turn), (f[i-1], reverse)):
                mapping = extend(x, y, target)
                if mapping is not None:
                    yield (mapping, target is turn) if with_orientation else mapping


def symmetry_features(cage):
    """Full-group face orbits and proper rotation axes in the ideal map.

    A nonidentity rotation fixes two cells setwise. Rotations around the
    same axis share these poles, so count them once, at maximal order.
    """
    group = list(automorphisms(cage, with_orientation=True))
    ids = {frozenset(f): i for i, f in enumerate(cage.faces)}
    families = [None] * len(ids)
    for cell, i in ids.items():
        if families[i] is not None:
            continue
        orbit = frozenset(ids[frozenset(p[v] for v in cell)] for p, _ in group)
        for j in orbit:
            families[j] = orbit

    poles = Counter()
    identity = tuple(range(cage.n))
    for p, proper in group:
        if not proper or p == identity:
            continue
        fixed = [(i,) for i, j in enumerate(p) if i == j]
        fixed.extend((a, b) for a, b in cage.edges if p[a] == b and p[b] == a)
        fixed.extend(tuple(sorted(f)) for f in ids if all(p[v] in f for v in f))
        if len(fixed) != 2:
            raise ValueError("Invalid rotation poles")
        poles[tuple(fixed)] += 1
    axes = {}
    for pair, count in poles.items():
        axes.setdefault(count+1, []).append(pair)
    return families, axes


def radial_distances(xyz):
    return np.linalg.norm(xyz-xyz.mean(axis=0), axis=1)


def point_group(order, sites):
    """Schwerdtfeger, Wirz & Avery (2015), Fig. 13. Fullerene graphs only."""
    m2, m4, m6 = sites[2], sites[4], sites[6]
    if order == 2:
        return {0: "Ci", 2: "C2"}.get(m2, "Cs")
    if order == 4:
        if m4 == 2:
            return "C2v"
        return {1: "S4", 3: "D2"}.get(m2, "C2h")
    if order == 6:
        if m6 == 2:
            return "C3v"
        return {0: "S6", 2: "D3"}.get(m2, "C3h")
    if order == 8:
        return {1: "D2d", 3: "D2h"}[m4]
    if order == 12:
        if m6 == 0:
            return "T"
        if m4 == 2:
            return "D3h"
        return "D6" if m2 == 2 else "D3d"
    if order == 20:
        return {0: "D5d", 2: "D5h"}[m4]
    if order == 24:
        if sites[12] == 0:
            return {0: "Th", 2: "Td"}[m6]
        return {0: "D6d", 2: "D6h"}[m4]
    return {1: "C1", 3: "C3", 10: "D5", 60: "I", 120: "Ih"}[order]


def symmetry(cage):
    group = list(automorphisms(cage))
    order = len(group)
    if not cage.classical:
        return dict(point_group="C1" if order == 1 else "Unclassified", group_order=order,
                    pentagon_pairs=cage.contacts, isolated_pentagon_rule=None)
    sites = Counter()
    # Each orbit contributes once, with stabilizer order |G| / |orbit|.
    for cells in ([(i,) for i in range(cage.n)], cage.edges, cage.faces):
        remaining = set(map(frozenset, cells))
        while remaining:
            cell = next(iter(remaining))
            orbit = {frozenset(p[i] for i in cell) for p in group}
            if not orbit <= remaining or order % len(orbit):
                raise ValueError("Inconsistent symmetry orbit")
            remaining.difference_update(orbit)
            sites[order // len(orbit)] += 1
    return dict(point_group=point_group(order, sites), group_order=order,
                pentagon_pairs=cage.contacts, isolated_pentagon_rule=cage.contacts == 0)


def principal_axes(centered):
    """Descending variances and corresponding unit row vectors."""
    values, vectors = np.linalg.eigh(centered.T @ centered / len(centered))
    return values[::-1].clip(min=0), vectors.T[::-1]


class Mesh:
    """Triangulate the oriented faces once. Recompute face centers per frame."""
    def __init__(self, faces):
        sizes = np.array(list(map(len, faces)))
        self.start = sizes.cumsum()-sizes
        self.face = np.repeat(np.arange(len(faces)), sizes)
        self.sizes = sizes[:, None]
        self.a = np.concatenate(faces)
        self.b = np.concatenate([np.roll(f, -1) for f in faces])

    def measure(self, xyz):
        p = xyz-xyz.mean(axis=0)
        values, _ = principal_axes(p)
        x, y, z = values
        rg2 = values.sum()
        a, b = p[self.a], p[self.b]
        center = (np.add.reduceat(a, self.start, axis=0)/self.sizes)[self.face]
        normals = np.cross(a-center, b-center)
        area = np.linalg.norm(normals, axis=1).sum()/2
        # Winding can be inward or outward. Sum signed tetrahedra first.
        volume = abs(np.einsum("ij,ij->", center, normals))/6
        if area <= 0 or rg2 <= 0 or not np.isfinite(area + volume + rg2):
            raise ValueError("Degenerate surface or invalid coordinates")
        return dict(Rg_sigma=np.sqrt(rg2), mesh_sphericity=36*np.pi*volume**2/area**3,
                    asphericity=(x-.5*(y+z))/rg2, acylindricity=(y-z)/rg2,
                    rms1_sigma=np.sqrt(x), rms2_sigma=np.sqrt(y), rms3_sigma=np.sqrt(z),
                    area_sigma2=area, volume_sigma3=volume)


def properties(cage):
    return dict(**symmetry(cage), initial=Mesh(cage.faces).measure(cage.xyz))
