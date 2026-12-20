"""Validate the primal graph independently, then embed and regularize its faces."""
from collections import Counter
import csv
from dataclasses import dataclass
import json
from pathlib import Path
from typing import Optional

import networkx as nx
import numpy as np
from scipy.optimize import minimize
from scipy.sparse.csgraph import shortest_path
from scipy.spatial.distance import pdist, squareform

from spiral import triangulate


def load_catalogue():
    """Keep v0.3 IDs stable and index the new face spirals by verified group."""
    original = json.loads(Path(__file__).with_name("spirals.json").read_text())
    index = json.loads(Path(__file__).with_name("symmetries.json").read_text())
    catalogue, previews = {}, {}
    for key, records in index.items():
        n = int(key)
        catalogue[n], previews[n] = [], {}
        for i, (code, group, pairs, psi, asph) in enumerate(records, 1):
            spiral = original[key][code-1] if isinstance(code, int) else code
            catalogue[n].append(spiral)
            previews[n][i] = dict(point_group=group, pentagon_pairs=pairs,
                                  initial=dict(mesh_sphericity=psi, asphericity=asph))
    return catalogue, previews


CATALOG, PREVIEWS = load_catalogue()

# Order the buttons by the size of the full group, then by family.
GROUPS = ("Ih", "I", "Th", "Td", "D6h", "D6d", "D5h", "D5d", "T", "D6",
          "D3h", "D3d", "D5", "D2h", "D2d", "D3", "C3h", "C3v", "S6",
          "D2", "C2h", "C2v", "S4", "C3", "C2", "Cs", "Ci", "C1")


def load_census():
    counts = {}
    with Path(__file__).with_name("census.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            per_group = {g: int(row[g]) for g in GROUPS if int(row[g])}
            if len(per_group) != int(row["groups"]) or sum(per_group.values()) != int(row["graphs"]):
                raise ValueError(f"Inconsistent census for MP{row['N']}")
            counts[int(row["N"])] = per_group
    return counts


CENSUS = load_census()


def preview_score(record):
    return record["pentagon_pairs"], -record["initial"]["mesh_sphericity"]


def representatives(n):
    rows = PREVIEWS[n]
    best = {}
    for i in sorted(rows, key=lambda i: preview_score(rows[i])):
        best.setdefault(rows[i]["point_group"], i)
    return {g: best[g] for g in GROUPS if g in best}


def default_variant(n):
    reps = representatives(n)
    for name in ("Ih", "I"):
        if name in reps:
            return reps[name]
    return min(reps.values(), key=lambda i: (preview_score(PREVIEWS[n][i]), i))


@dataclass
class Cage:
    n: int
    variant: int
    spiral: list
    edges: list
    faces: list
    xyz: np.ndarray
    source: str = "catalogue"
    generation_seed: Optional[int] = None
    import_info: Optional[dict] = None

    @property
    def classical(self):
        return all(len(f) in (5, 6) for f in self.faces)

    @property
    def contacts(self):
        return sum(k == 2 for k in Counter(
            tuple(sorted((u, v))) for f in self.faces if len(f) == 5
            for u, v in zip(f, f[1:] + f[:1])).values())


def validate(graph, n, *, extended=False):
    if (len(graph) != n or graph.number_of_edges() != 3*n//2
            or nx.number_of_selfloops(graph) or any(d != 3 for _, d in graph.degree)
            or not nx.is_connected(graph) or nx.node_connectivity(graph) != 3):
        raise ValueError("Expected a simple 3-connected cubic graph")
    planar, embedding = nx.check_planarity(graph)
    if not planar:
        raise ValueError("Non-planar cage")
    visited, faces = set(), []
    for u, v in embedding.edges():
        if (u, v) not in visited:
            face = embedding.traverse_face(u, v, visited)
            if len(set(face)) != len(face):
                raise ValueError("Repeated vertex on a face")
            faces.append(face)
    if (len(visited) != 3*n or n - graph.number_of_edges() + len(faces) != 2
            or sum(6-len(f) for f in faces) != 12):
        raise ValueError("Invalid closed spherical embedding")
    if not extended and any(len(f) not in (5, 6) for f in faces):
        raise ValueError("Cage does not have the requested pentagon/hexagon faces")
    return faces


def topology(n, pent):
    if n < 20 or n % 2 or n == 22:
        raise ValueError("Choose 20 or an even number from 24 to 240")
    nf = n // 2 + 2
    if len(set(pent)) != 12 or len(pent) != 12 or not 1 <= min(pent) <= max(pent) <= nf:
        raise ValueError("Need twelve distinct one-based pentagon indices")
    sizes = [5 if i+1 in pent else 6 for i in range(nf)]
    tri = triangulate(sizes)
    if not tri or len(tri) != n:
        raise ValueError("Face spiral does not close")
    side = {}
    for i, (a, b, c) in enumerate(tri):
        for uv in [(a, b), (b, c), (c, a)]:
            if uv in side:
                raise ValueError("Duplicate oriented side")
            side[uv] = i
    if any((v, u) not in side for u, v in side):
        raise ValueError("Open surface")
    g = nx.Graph()
    g.add_nodes_from(range(n))
    g.add_edges_from((i, side[v, u]) for (u, v), i in side.items() if u < v)
    return g, validate(g, n)


def embed(graph, faces):
    """Regularize a spectral preview, accounting for long tubular cages."""
    n = len(graph)
    eigen, vectors = np.linalg.eigh(3*np.eye(n) - nx.to_numpy_array(graph, range(n)))
    # On a tube the second mode can be another longitudinal harmonic.
    # Try transverse pairs in increasing spectral order. Reject collapsed
    # or folded projections before optimizing the polygon chords.
    a = np.concatenate(faces)
    b = np.concatenate([f[1:]+f[:1] for f in faces])
    c = np.concatenate([f[2:]+f[:2] for f in faces])
    for j in range(2, min(n-1, 13)):
        xyz = vectors[:, [1, j, j+1]]
        lengths = np.linalg.norm(xyz, axis=1)
        if lengths.min() < 1e-10:
            continue
        xyz = xyz/lengths[:, None]
        if j != 2:
            xyz[:, 0] *= np.sqrt(eigen[j]/eigen[1])
        turn = np.einsum("ij,ij->i", np.cross(xyz[a], xyz[b]), xyz[c])
        if np.max(abs(turn)) < 1e-10:
            continue
        if j != 2 and min(np.sum(turn > 1e-10), np.sum(turn < -1e-10)) > n//4:
            continue
        try:
            return regularize(graph, faces, xyz)
        except ValueError:
            continue
    return distance_embedding(graph, faces)


def distance_embedding(graph, faces):
    """Fallback for elongated cages with mixed axial and transverse modes.

    Classical multidimensional scaling of graph distances gives a second
    initial guess. Keep the same polygon fit and all distance safeguards.
    """
    n = len(graph)
    paths = shortest_path(nx.to_numpy_array(graph, range(n)), directed=False, unweighted=True)
    squared = paths**2
    means = squared.mean(axis=1)
    gram = -.5*(squared - means[:, None] - means[None, :] + means.mean())
    values, vectors = np.linalg.eigh(gram)
    basis = vectors[:, -3:]
    coords = basis * np.sqrt(values[-3:].clip(min=0))
    norms = np.linalg.norm(basis, axis=1, keepdims=True)
    u, v = np.array(list(graph.edges)).T
    radius = np.sqrt(n * 3*np.sqrt(3) / (16*np.pi))
    for guess in (coords, coords / np.maximum(norms, 1e-12)):
        length = np.linalg.norm(guess[u] - guess[v], axis=1).mean()
        if length > 1e-12:
            try:
                return regularize(graph, faces, guess / (length * radius))
            except ValueError:
                continue
    raise ValueError("Unsafe starting distances. Choose another isomer.")


def regularize(graph, faces, xyz):
    n = len(graph)
    bond = 1.39
    radius = bond * np.sqrt(n * 3*np.sqrt(3) / (16*np.pi))
    xyz *= radius
    terms = [(a, b, bond, 8.) for a, b in graph.edges]
    for f in faces:
        theta = np.pi/len(f)
        for i, a in enumerate(f):
            for j in range(i+2, len(f)):
                if j-i != len(f)-1:
                    terms.append((a, f[j], bond*np.sin(theta*(j-i))/np.sin(theta), 1.))
    a, b, target, weights = np.array(terms).T
    a, b = a.astype(int), b.astype(int)

    def loss(q):
        p = q.reshape(-1, 3)
        vec = p[a]-p[b]
        d = np.linalg.norm(vec, axis=1)
        e = d-target
        forces = vec * (e*weights/np.maximum(d, 1e-14))[:, None]
        grad = np.column_stack([np.bincount(a, w, n)-np.bincount(b, w, n)
                                for w in forces.T])
        return 0.5*np.dot(weights, e*e), grad.ravel()

    fit = minimize(loss, xyz.ravel(), jac=True, method="L-BFGS-B",
                   options={"maxiter": 500, "ftol": 1e-10})
    pts = fit.x.reshape(n, 3)
    pts -= pts.mean(axis=0)
    distances = squareform(pdist(pts))
    u, v = np.array(list(graph.edges)).T
    lengths = distances[u, v]
    distances[u, v] = distances[v, u] = np.inf
    np.fill_diagonal(distances, np.inf)
    if (not np.isfinite(pts).all() or lengths.max() >= 1.6 or lengths.min() < 1.1
            or distances.min() < 1.9):
        raise ValueError("Unsafe starting distances. Choose another isomer.")
    return pts


def build(n=52, variant=1):
    if n not in CATALOG or not 1 <= variant <= len(CATALOG[n]):
        raise ValueError("Choose 20 or even N from 24 to 240 and an available isomer.")
    return from_spiral(n, variant, CATALOG[n][variant-1], "catalogue")


def from_spiral(n, variant, spiral, source="import", generation_seed=None):
    if (type(n) is not int or n not in CATALOG or not isinstance(spiral, list)
            or len(spiral) != 12 or any(type(i) is not int for i in spiral)
            or spiral != sorted(spiral)):
        raise ValueError("Invalid size or pentagon indices")
    graph, faces = topology(n, spiral)
    edges = sorted(tuple(sorted(e)) for e in graph.edges)
    return Cage(n, variant, spiral, edges, faces, embed(graph, faces), source, generation_seed)
