"""Closed genus-zero targets, nearest-surface queries and local triangulation edits."""
from collections import defaultdict

import numpy as np
from scipy.spatial import Delaunay, QhullError, cKDTree


def dot(a, b):
    return np.einsum("...i,...i->...", a, b)


def normals(tri):
    return np.cross(tri[:, 1]-tri[:, 0], tri[:, 2]-tri[:, 0])


def sides(cells):
    """Directed edge -> (triangle, opposite vertex)."""
    return {(i, j): (t, k) for t, (a, b, c) in enumerate(cells.tolist())
            for i, j, k in ((a, b, c), (b, c, a), (c, a, b))}


def intersections(tri, cells):
    """Sweep bounding boxes. Test triangle pairs on separating axes, including coplanar pairs."""
    lo, hi = tri.min(axis=1), tri.max(axis=1)
    axis = np.argmax(np.ptp(lo, axis=0))
    order = np.argsort(lo[:, axis])
    end = np.searchsorted(lo[order, axis], hi[:, axis], side="right")
    for start in range(0, len(order), 256):
        pairs = []
        for k in range(start, min(len(order), start+256)):
            i = order[k]
            js = order[k+1:end[i]]
            overlap = np.all((hi[i] >= lo[js]) & (lo[i] <= hi[js]), axis=1)
            pairs.extend((i, j) for j in js[overlap])
        if not pairs:
            continue
        i, j = np.array(pairs).T
        shared = (cells[i, :, None] == cells[j, None, :]).any(axis=(1, 2))
        a, b = tri[i].copy(), tri[j].copy()
        # Shared edges and corners are legal contacts. Test the interiors there.
        for patch in (a, b):
            patch[shared] += 1e-7*(patch[shared].mean(axis=1, keepdims=True)-patch[shared])
        u, v = np.roll(a, -1, axis=1)-a, np.roll(b, -1, axis=1)-b
        x, y = normals(a)[:, None], normals(b)[:, None]
        axes = np.concatenate((x, y, np.cross(u[:, :, None], v[:, None, :]).reshape(-1, 9, 3),
                               np.cross(x, u), np.cross(y, v)), axis=1)
        ap = np.einsum("ijk,ilk->ijl", axes, a)
        bp = np.einsum("ijk,ilk->ijl", axes, b)
        gap = np.maximum(ap.min(axis=2)-bp.max(axis=2), bp.min(axis=2)-ap.max(axis=2))
        if np.any(np.all(gap <= 1e-12*np.linalg.norm(axes, axis=2), axis=1)):
            raise ValueError("Surface intersects itself. Check the mesh or increase the bead count.")


def checked(points, cells):
    """Require one embedded oriented sphere, including a single link at every vertex."""
    if (points.ndim != 2 or points.shape[1] != 3 or not np.isfinite(points).all()
            or cells.ndim != 2 or cells.shape[1] != 3 or len(cells) < 4
            or cells.dtype.kind not in "iu" or cells.min() < 0 or cells.max() >= len(points)):
        raise ValueError("Invalid surface vertices or triangles.")
    side = sides(cells)
    if (len(side) != 3*len(cells) or any((j, i) not in side for i, j in side)
            or len(points)-len(side)//2+len(cells) != 2):
        raise ValueError("Use one closed, consistently wound genus-zero surface.")
    neighbors = defaultdict(set)
    for i, j in side:
        neighbors[i].add(j)
    reached, stack = set(), [0]
    while stack:
        i = stack.pop()
        if i not in reached:
            reached.add(i)
            stack.extend(neighbors[i]-reached)
    if len(reached) != len(points):
        raise ValueError("Use one connected surface.")
    for i, ring in neighbors.items():
        j = next(iter(ring))
        seen = set()
        while j not in seen:
            seen.add(j)
            j = side[i, j][1]
        if seen != ring:
            raise ValueError("Pinched surface vertex.")
    tri = points[cells]
    span = np.ptp(points, axis=0).max()
    if span <= 0 or np.min(np.linalg.norm(normals(tri), axis=1)) <= 1e-12*span**2:
        raise ValueError("Degenerate surface triangle.")
    intersections(tri/span, cells)


def alpha_shape(points):
    """Search the solid tetrahedral alpha complex for a single closed boundary."""
    pts = np.unique(points, axis=0)
    try:
        delaunay = Delaunay(pts)
    except QhullError as exc:
        raise ValueError("Alpha shape needs a 3D point cloud.") from exc
    tets = delaunay.simplices
    rel = pts[tets[:, 1:]]-pts[tets[:, :1]]
    valid = np.abs(np.linalg.det(rel)) > 1e-13*np.ptp(pts, axis=0).max()**3
    radius = np.full(len(tets), np.inf)
    x = rel[valid]
    center = np.linalg.solve(2*x, dot(x, x)[..., None])[..., 0]
    radius[valid] = np.linalg.norm(center, axis=1)
    first = np.full(len(pts), np.inf)
    np.minimum.at(first, tets.ravel(), np.repeat(radius, 4))
    lower = first.max()
    candidates = radius[np.isfinite(radius) & (radius >= lower)]
    if not len(candidates):
        raise ValueError("No solid alpha complex covers all sites.")
    # Search in radius order. Requiring coverage alone can leave pinches or voids.
    radii = np.r_[np.quantile(candidates, np.linspace(0, 1, 33)**2),
                  np.geomspace(lower, min(candidates.max(), np.ptp(pts, axis=0).max()), 60)]
    for r in np.unique(radii):
        inside = radius <= r*(1+1e-10)
        # Qhull may insert zero-volume tetrahedra on coplanar grids. Fill only
        # slivers surrounded on at least three sides to avoid internal cracks.
        if not valid.all():
            for _ in range(3):
                interior = np.r_[inside, False][delaunay.neighbors].sum(axis=1)
                inside |= ~valid & (interior >= 3)
        boundary = inside[:, None] & ~np.r_[inside, False][delaunay.neighbors]
        t, k = np.nonzero(boundary)
        faces = tets[t[:, None], (k[:, None]+[1, 2, 3]) % 4]
        inward = dot(normals(pts[faces]), pts[tets[t, k]]-pts[faces[:, 0]]) > 0
        faces[inward] = faces[inward, ::-1]
        ids, inv = np.unique(faces.ravel(), return_inverse=True)
        cells = inv.reshape(-1, 3)
        if len(cells) != 2*len(ids)-4:
            continue
        try:
            checked(pts[ids], cells)
        except ValueError:
            continue
        return pts[ids], cells, float(r)
    raise ValueError("No single closed alpha surface found. Supply mesh faces or choose Convex hull.")


class Surface:
    def __init__(self, tri):
        self.tri = tri
        self.centers = tri.mean(axis=1)
        self.tree = cKDTree(self.centers)
        self.bound = np.linalg.norm(tri-self.centers[:, None], axis=2).max(axis=1)
        self.area = np.linalg.norm(normals(tri), axis=1)/2

    def closest(self, points):
        """Exact point-to-triangle search with conservative centroid balls."""
        d, _ = self.tree.query(points)
        limit = d+self.bound.max()+1e-10
        hits = self.tree.query_ball_point(points, limit)
        i = np.repeat(np.arange(len(points)), [len(h) for h in hits])
        j = np.concatenate(hits).astype(int)
        keep = np.linalg.norm(points[i]-self.centers[j], axis=1) <= d[i]+self.bound[j]+1e-10
        i, j = i[keep], j[keep]
        q = points[i]
        a, b, c = self.tri[j].transpose(1, 0, 2)
        u, v = b-a, c-a
        normal = np.cross(u, v)
        denom = dot(normal, normal)
        s = dot(np.cross(q-a, v), normal)/denom
        t = dot(np.cross(u, q-a), normal)/denom
        proj = a+s[:, None]*u+t[:, None]*v
        error = np.where((s >= 0) & (t >= 0) & (s+t <= 1), dot(q-proj, q-proj), np.inf)
        for start, edge in ((a, u), (a, v), (b, c-b)):
            p = start+(dot(q-start, edge)/dot(edge, edge)).clip(0, 1)[:, None]*edge
            dist = dot(q-p, q-p)
            better = dist < error
            proj[better] = p[better]
            error[better] = dist[better]
        minima = np.minimum.reduceat(error, np.r_[0, np.flatnonzero(np.diff(i))+1])
        out = np.empty_like(points, dtype=float)
        best = error == minima[i]
        out[i[best]] = proj[best]
        return out

    def sample(self, count=1024, seed=80):
        rng = np.random.default_rng(seed)
        indices = rng.choice(len(self.tri), count, p=self.area/self.area.sum())
        w = rng.exponential(size=(count, 3))
        return np.einsum("ij,ijk->ik", w/w.sum(axis=1, keepdims=True), self.tri[indices])


def resize(points, cells, count):
    """Split long edges or collapse independent short ones with the sphere link condition."""
    while len(points) != count:
        side = sides(cells)
        pairs = np.array([(a, b) for a, b in side if a < b])
        lengths = np.linalg.norm(points[pairs[:, 0]]-points[pairs[:, 1]], axis=1)
        if len(points) < count:
            extra, split, used = [], [], set()
            for k in np.argsort(-lengths):
                a, b = pairs[k]
                i, c = side[a, b]
                j, d = side[b, a]
                if i in used or j in used:
                    continue
                v = len(points)+len(extra)
                extra.append((points[a]+points[b])/2)
                cells[i], cells[j] = [a, v, c], [b, v, d]
                split.extend(([v, b, c], [v, a, d]))
                used.update((i, j))
                if v+1 == count:
                    break
            points, cells = np.vstack((points, extra)), np.vstack((cells, split))
            continue
        neighbors = defaultdict(set)
        for a, b in side:
            neighbors[a].add(b)
        locked = set()
        mapping = np.arange(len(points))
        removed = 0
        for k in np.argsort(lengths):
            a, b = pairs[k]
            if a in locked or b in locked or len(neighbors[a] & neighbors[b]) != 2:
                continue
            mapping[b] = a
            points[a] = (points[a]+points[b])/2
            locked.update(neighbors[a] | neighbors[b])
            removed += 1
            if len(points)-removed == count:
                break
        if not removed:
            raise ValueError("Could not simplify this mesh safely. Try more beads.")
        cells = mapping[cells]
        cells = cells[np.all(cells != np.roll(cells, 1, axis=1), axis=1)]
        ids, inv = np.unique(cells.ravel(), return_inverse=True)
        points, cells = points[ids], inv.reshape(-1, 3)
    return points, cells


def improve(points, cells):
    """Prefer shorter diagonals and balanced valences while preserving winding."""
    side = sides(cells)
    candidates = [(a, b, c, side[b, a][1], i, side[b, a][0])
                  for (a, b), (i, c) in side.items() if a < b and (c, side[b, a][1]) not in side]
    if not candidates:
        return
    a, b, c, d, i, j = np.array(candidates).T
    degree = np.bincount(cells.ravel())
    old = np.linalg.norm(points[a]-points[b], axis=1)
    new = np.linalg.norm(points[c]-points[d], axis=1)
    gain = (old-new)/old.mean()+.15*(degree[a]+degree[b]-degree[c]-degree[d]-2)
    n = normals(points[cells])
    ref = n[i]+n[j]
    first, second = np.column_stack((c, d, b)), np.column_stack((d, c, a))
    ok = (gain > .01) & (degree[a] > 4) & (degree[b] > 4)
    for tri in (first, second):
        ok &= dot(normals(points[tri]), ref) > 0
    locked = set()
    for k in np.argsort(-gain):
        if ok[k] and locked.isdisjoint(candidates[k][:4]):
            cells[i[k]], cells[j[k]] = first[k], second[k]
            locked.update(candidates[k][:4])


def coverage(points, samples, cap=None):
    """Weighted local surface means. Give missed features more influence."""
    distance, index = cKDTree(points).query(samples)
    weights = distance**2
    if cap is not None:
        weights = weights.clip(max=cap)
    total = np.bincount(index, weights, len(points))
    sums = np.column_stack([np.bincount(index, x*weights, len(points)) for x in samples.T])
    return sums/np.maximum(total[:, None], 1e-14), total


def triangulate(points, cells, target, n):
    p, t = resize(points.copy(), cells.copy(), n//2+2)
    p = target.closest(p)
    samples = target.sample(8192)
    for _ in range(12):
        improve(p, t)
        i, j = t.ravel(), np.roll(t, -1, axis=1).ravel()
        means = np.column_stack([np.bincount(i, x) for x in p[j].T])/np.bincount(i)[:, None]
        local, weight = coverage(p, samples)
        ok = weight > 0
        means[ok] = .25*means[ok]+.75*local[ok]
        p = target.closest(.45*p+.55*means)
    if len(t) != n:
        raise ValueError("Unexpected triangle count after remeshing.")
    return p, t
