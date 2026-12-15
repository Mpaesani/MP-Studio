"""Validate the primal graph independently, then embed and regularize its faces."""
from collections import Counter
from dataclasses import dataclass
import json
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.optimize import minimize
from scipy.spatial.distance import pdist, squareform

from spiral import triangulate

CATALOG = {int(k): v for k, v in json.loads(
    Path(__file__).with_name("spirals.json").read_text()).items()}


@dataclass
class Cage:
    n: int
    variant: int
    spiral: list
    edges: list
    faces: list
    xyz: np.ndarray

    @property
    def contacts(self):
        return sum(k == 2 for k in Counter(
            tuple(sorted((u, v))) for f in self.faces if len(f) == 5
            for u, v in zip(f, f[1:] + f[:1])).values())


def validate(graph, n):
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
            or Counter(map(len, faces)) != Counter({5: 12, 6: n//2-10} if n > 20 else {5: 12})):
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
    # Three lowest nonconstant graph modes. Regular polygon chords remove
    # local metric distortion without putting angle terms in the MD model.
    n = len(graph)
    _, vectors = np.linalg.eigh(3*np.eye(n) - nx.to_numpy_array(graph, range(n)))
    xyz = vectors[:, 1:4].copy()
    xyz /= np.linalg.norm(xyz, axis=1)[:, None]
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
        forces = vec * (e*weights/d)[:, None]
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
    spiral = CATALOG[n][variant-1]
    graph, faces = topology(n, spiral)
    edges = sorted(tuple(sorted(e)) for e in graph.edges)
    return Cage(n, variant, spiral, edges, faces, embed(graph, faces))
