"""Shape-only remeshing. All distances in the fitter are reduced MP units."""
from collections import Counter

import networkx as nx
import numpy as np
from scipy.optimize import minimize
from scipy.spatial import ConvexHull, QhullError, cKDTree

from cage import CATALOG, Cage, build, default_variant, validate
from external import compatible, distances
from properties import properties
from structure_io import read_structure
from surface import Surface, alpha_shape, checked, coverage, triangulate


def unit(x):
    norm = np.linalg.norm(x, axis=1)
    if np.any(norm < 1e-12):
        raise ValueError("Degenerate direction. Try another resolution or the convex hull.")
    return x/norm[:, None]


def sphere(n):
    k = np.arange(n)
    z = 1-(2*k+1)/n
    a = np.pi*(3-np.sqrt(5))*k
    r = np.sqrt(1-z*z)
    return np.column_stack((r*np.cos(a), r*np.sin(a), z))


def check_surface(tri):
    """Check that the oriented spherical triangles cover the sphere once."""
    a, b, c = unit(tri.reshape(-1, 3)).reshape(tri.shape).transpose(1, 0, 2)
    det = np.sum(a*np.cross(b, c), axis=1)
    denom = 1+np.sum(a*b+b*c+c*a, axis=1)
    if (np.min(np.abs(det)) < 1e-10 or det.min()*det.max() < 0
            or abs(np.sum(np.arctan2(np.abs(det), denom))-2*np.pi) > 1e-6):
        raise ValueError("Surface folds or wraps around the center. Try convex mode or more nodes.")


def radii(tri, directions):
    """Ray d meets triangle T where (r d) T^-1 has positive weights summing to one."""
    inv = np.linalg.inv(tri)
    result = []
    for start in range(0, len(directions), 64):
        block = directions[start:start+64]
        best = np.zeros(len(block))
        for j in range(0, len(inv), 2048):
            w = np.einsum("ij,tjk->itk", block, inv[j:j+2048])
            inside = np.all(w >= -1e-9, axis=2)
            best = np.maximum(best, np.where(inside, w.sum(axis=2), 0).max(axis=1))
        if np.any(best <= 0):
            raise ValueError("Surface is open along a sampled ray.")
        result.extend(1/best)
    return np.asarray(result)


def envelope(raw, surface, *, direct=False):
    pts = np.array(list(raw.points.values()), dtype=float)
    if (len(pts) < 4 or not np.isfinite(pts).all()
            or np.linalg.matrix_rank(pts-pts.mean(axis=0)) < 3):
        raise ValueError("Need at least four finite, non-coplanar sites.")
    if surface == "auto":
        surface = "mesh" if raw.faces else "convex"
    if surface == "alpha":
        vertices, cells, radius = alpha_shape(pts)
        origin = vertices.mean(axis=0)
        return vertices-origin, cells, origin, surface, radius
    if surface == "mesh":
        if not raw.faces:
            raise ValueError("Mesh mode needs closed OBJ or VRML faces. Use convex for sites.")
        ids = {key: i for i, key in enumerate(raw.points)}
        sides = Counter()
        triangles = []
        for f in raw.faces:
            if len(set(f)) != len(f) or any(k not in ids for k in f):
                raise ValueError("Invalid polygon indices.")
            sides.update(zip(f, f[1:]+f[:1]))
            triangles.extend([ids[f[0]], ids[u], ids[v]] for u, v in zip(f[1:-1], f[2:]))
        if (any(count != 1 or (j, i) not in sides for (i, j), count in sides.items())
                or len(set(i for i, j in sides))-len(sides)//2+len(raw.faces) != 2):
            raise ValueError("Use one closed, consistently wound genus-zero mesh or select Convex.")
        ids, inv = np.unique(np.asarray(triangles).ravel(), return_inverse=True)
        origin = pts[ids].mean(axis=0)
        if direct:
            vertices, cells = pts[ids]-origin, inv.reshape(-1, 3)
            checked(vertices, cells)
            return vertices, cells, origin, surface, None
        tri = pts[triangles]-origin
        try:
            check_surface(tri)
        except ValueError as exc:
            raise ValueError("Classical fitting needs one hit per ray. Choose Adaptive for deep bends.") from exc
    elif surface == "convex":
        try:
            hull = ConvexHull(pts)
        except QhullError as exc:
            raise ValueError("Cannot construct a 3D hull. Check coordinates.") from exc
        origin = pts[hull.vertices].mean(axis=0)
        tri = pts[hull.simplices]-origin
    else:
        raise ValueError("Choose auto, mesh or convex.")
    return tri, origin, surface


def project(tri, points):
    d = unit(points)
    return d*radii(tri, d)[:, None]


def dual(n, tri, areas):
    """Lloyd sites on the target, spherical Delaunay triangulation, then its dual."""
    count = n//2 + 2
    rng = np.random.default_rng(75)
    m = count*256
    sample = tri[rng.choice(len(tri), m, p=areas/areas.sum())]
    w = rng.exponential(size=(m, 3))
    points = np.einsum("ij,ijk->ik", w/w.sum(axis=1, keepdims=True), sample)
    sites = project(tri, sphere(count))
    for _ in range(24):
        nearest = cKDTree(sites).query(points)[1]
        sizes = np.bincount(nearest, minlength=count)
        if not sizes.all():
            raise ValueError("Surface too thin for this grid. Try a classical fit.")
        means = np.column_stack([np.bincount(nearest, v) for v in points.T])/sizes[:, None]
        sites = project(tri, means)
    cells = ConvexHull(unit(sites)).simplices
    edges, faces = dual_graph(n, cells)
    return edges, faces, project(tri, sites[cells].mean(axis=1))


def dual_graph(n, cells):
    if len(cells) != n:
        raise ValueError("Degenerate triangulation. Try another resolution.")
    sides = {}
    for i, (a, b, c) in enumerate(cells.tolist()):
        for edge in ((a, b), (b, c), (c, a)):
            sides.setdefault(tuple(sorted(edge)), []).append(i)
    graph = nx.Graph()
    graph.add_nodes_from(range(n))
    graph.add_edges_from(sides.values())
    faces = validate(graph, n, extended=True)
    edges = sorted(graph.edges)
    return edges, faces


def relax(tri, start, edges, faces, target_surface=None):
    """Alternate surface targets and elastic regularization before MD only."""
    n = len(start)
    terms = [(a, b, 1.39, 12.) for a, b in edges]
    for f in faces:
        theta = np.pi/len(f)
        terms.extend((a, f[j], 1.39*np.sin(theta*(j-i))/np.sin(theta), .45)
                     for i, a in enumerate(f) for j in range(i+2, len(f)) if j-i != len(f)-1)
    u, v, target, weights = np.array(terms).T
    u, v = u.astype(int), v.astype(int)
    nonbond = np.ones((n, n), bool)
    a, b = np.array(edges).T
    nonbond[a, b] = nonbond[b, a] = False
    # Keep every face fan visible from the common origin. Penalize the signed
    # triple product before it changes sign, including the moving center term.
    cell, left, right = np.array([(k, i, j) for k, f in enumerate(faces)
                                  for i, j in zip(f, f[1:]+f[:1])]).T
    sizes = np.bincount(cell)[:, None]
    def collect(ids, values, count):
        return np.column_stack([np.bincount(ids, x, count) for x in values.T])

    centers = (collect(cell, start[left], len(faces))/sizes)[cell]
    sign = np.sign(np.sum(np.cross(start[left], start[right])*centers))

    def loss(q):
        p = q.reshape(-1, 3)
        i, j = cKDTree(p).query_pairs(2.01, output_type="ndarray").T
        keep = nonbond[i, j]
        i, j = np.r_[u, i[keep]], np.r_[v, j[keep]]
        delta = p[i]-p[j]
        d = np.linalg.norm(delta, axis=1)
        err = d-2.01
        err[:len(u)] = d[:len(u)]-target
        deriv = 40*err
        deriv[:len(u)] = weights*err[:len(u)]
        vec = delta*(deriv/np.maximum(d, 1e-12))[:, None]
        drift = p-anchor
        grad = np.column_stack([np.bincount(i, x, n)-np.bincount(j, x, n) for x in vec.T])
        if target_surface is not None:
            return .5*(np.dot(err, deriv)+weight*np.sum(drift**2)), (grad+weight*drift).ravel()
        centers = (collect(cell, p[left], len(faces))/sizes)[cell]
        cross = np.cross(p[left], p[right])
        deficit = np.minimum(sign*np.sum(centers*cross, axis=1)-.25, 0)
        if np.any(deficit):
            coeff = (sign*20*deficit)[:, None]
            dc = collect(cell, coeff*cross, len(faces))/sizes
            grad += collect(left, coeff*np.cross(p[right], centers)+dc[cell], n)
            grad += collect(right, coeff*np.cross(centers, p[left]), n)
        energy = np.dot(err, deriv)+np.sum(drift**2)+20*np.dot(deficit, deficit)
        return .5*energy, (grad+drift).ravel()

    p = start
    if target_surface is not None:
        samples = target_surface.sample(8192)
        weight = 3.
    for _ in range(8 if target_surface is not None else 6):
        anchor = target_surface.closest(p) if target_surface is not None else project(tri, p)
        if target_surface is not None:
            local, total = coverage(p, samples, cap=4)
            strength = .7*(total*n/len(samples)).clip(0, 1)
            anchor += strength[:, None]*(local-anchor)
        fit = minimize(loss, p.ravel(), jac=True, method="L-BFGS-B", options={"maxiter": 180})
        if not np.isfinite(fit.fun):
            raise ValueError("Geometry fit failed. Try another resolution.")
        p = fit.x.reshape(n, 3)
    if target_surface is not None and not compatible(distances(p, edges)):
        # A final geometric pass prioritizes acceptable distances over target coverage.
        anchor, weight = p.copy(), 1.
        fit = minimize(loss, p.ravel(), jac=True, method="L-BFGS-B", options={"maxiter": 180})
        if np.isfinite(fit.fun):
            p = fit.x.reshape(n, 3)
    return p


def fitted_radii(cage, xyz):
    tri = np.array([[xyz[f].mean(axis=0), xyz[i], xyz[j]]
                    for f in cage.faces for i, j in zip(f, f[1:]+f[:1])])
    check_surface(tri)
    return radii(tri, sphere(1024))


def surface_profile(cage, xyz, reference):
    """Check the fitted polygon fans and sample distances in both directions."""
    # Planarity checks can return a different face order or reverse all cycles
    # after reload. Fix the sample ordering independently of those choices.
    faces = sorted(cage.faces, key=sorted)
    centers = [xyz[sorted(f)].mean(axis=0) for f in faces]
    points = np.vstack((xyz, centers))
    cells = np.array([(cage.n+k, i, j) for k, f in enumerate(faces)
                      for i, j in zip(f, f[1:]+f[:1])])
    checked(points, cells)
    cells[:, 1:] = np.sort(cells[:, 1:], axis=1)
    fitted = Surface(points[cells[np.lexsort(cells.T[::-1])]])
    samples = []
    for source, target in ((reference, fitted), (fitted, reference)):
        p = source.sample(seed=801 if source is reference else 802)
        q = target.closest(p)
        samples.append(np.column_stack((p, q, np.linalg.norm(q-p, axis=1))))
    return np.vstack(samples)


def overlay_points(cage):
    info = cage.import_info
    if "target_cells" in info:
        return Surface(np.asarray(info["target_points"])[info["target_cells"]]).sample(seed=801)-info["offset"]
    ref = np.asarray(info["reference_radii"])
    return sphere(len(ref))*ref[:, None]-info["offset"]


def write_profile(folder, cage):
    if "shape" in cage.import_info:
        from shapes import obj_bytes
        info = cage.import_info
        (folder / "target.obj").write_bytes(obj_bytes(info["shape"], info["parameters"]))
    if "target_cells" in cage.import_info:
        info = cage.import_info
        ref = Surface(np.asarray(info["target_points"])[info["target_cells"]])
        profile = surface_profile(cage, cage.xyz+info["offset"], ref)
        np.savetxt(folder / "surface_profile.csv", np.column_stack((np.repeat([0, 1], 1024), profile)),
                   header="from_fit,x,y,z,nearest_x,nearest_y,nearest_z,distance_sigma", comments="", delimiter=",")
        return
    ref = np.asarray(cage.import_info["reference_radii"])
    fitted = fitted_radii(cage, cage.xyz+cage.import_info["offset"])
    np.savetxt(folder / "radial_profile.csv", np.column_stack((sphere(1024), ref, fitted, fitted-ref)),
               header="dx,dy,dz,target_sigma,fit_sigma,delta_sigma", comments="", delimiter=",")


def measure(cage, info, xyz, reference=None):
    # Use the same origin and scale for both surfaces. Never align away a shape error.
    if reference is not None:
        profile = surface_profile(cage, xyz, reference)
        samples = profile[:1024, :3]
        ref = np.linalg.norm(samples-samples.mean(axis=0), axis=1)
        delta = profile[:, -1]
    else:
        ref = np.asarray(info["reference_radii"], dtype=float)
        if ref.shape != (1024,) or not np.isfinite(ref).all() or ref.min() <= 0:
            raise ValueError("Invalid reference radii.")
        delta = fitted_radii(cage, xyz)-ref
    rms = float(np.sqrt(np.mean(delta**2)))
    stats = distances(xyz, cage.edges)
    info.update(initial=stats, compatible=compatible(stats), fidelity_rmsd_sigma=rms,
                relative_error=rms/float(np.sqrt(np.mean(ref**2))),
                peak_error_sigma=float(np.max(np.abs(delta))), offset=xyz.mean(axis=0).tolist())
    cage.xyz = xyz-xyz.mean(axis=0)
    if info.get("shape") == "biconcave":
        from shapes import biconcave_profile
        info["thickness"] = biconcave_profile(cage, xyz, info)
    cage.import_info = info
    return cage, properties(cage)


def fit_direct(raw, info, n, surface):
    points, cells, origin, surface, radius = envelope(raw, surface, direct=True)
    area = Surface(points[cells]).area.sum()
    scale = np.sqrt(n*3*np.sqrt(3)*1.39**2/(4*area))
    points *= scale
    target = Surface(points[cells])
    sites, triangles = triangulate(points, cells, target, n)
    edges, faces = dual_graph(n, triangles)
    initial = target.closest(sites[triangles].mean(axis=1))
    xyz = relax(None, initial, edges, faces, target)
    info.update(mode="remesh", surface=surface, method="adaptive", origin=origin.tolist(),
                sites=len(raw.points), area=float(area), scale=float(scale), alpha_radius=radius,
                target_points=points.tolist(), target_cells=cells.tolist())
    cage = Cage(n, 0, [], edges, faces, xyz, source="remesh")
    return measure(cage, info, xyz, target)


def remesh(path, n=180, method="adaptive", surface="auto", chain=None):
    if n not in CATALOG:
        raise ValueError("Choose 20 or even N from 24 to 240.")
    raw, info = read_structure(path, chain, arbitrary=True)
    if surface == "alpha" and method != "adaptive":
        raise ValueError("Choose Adaptive for an alpha shape.")
    if method == "adaptive" and (surface in ("mesh", "alpha") or (surface == "auto" and raw.faces)):
        return fit_direct(raw, info, n, surface)
    tri, origin, surface = envelope(raw, surface)
    a, b, c = tri.transpose(1, 0, 2)
    areas = np.linalg.norm(np.cross(b-a, c-a), axis=1)/2
    scale = np.sqrt(n*3*np.sqrt(3)*1.39**2/(4*areas.sum()))
    tri *= scale
    if method == "adaptive":
        edges, faces, initial = dual(n, tri, areas)
    elif method == "classical":
        template = build(n, default_variant(n))
        edges, faces = template.edges, template.faces
        # Stretch the seed along the principal directions of the target.
        vals, axes = np.linalg.eigh(np.cov(tri.mean(axis=1).T, aweights=areas))
        initial = project(tri, ((template.xyz @ axes)*np.sqrt(vals.clip(min=1e-10))) @ axes.T)
        info["template"] = template.variant
    else:
        raise ValueError("Choose adaptive or classical.")
    xyz = relax(tri, initial, edges, faces)
    info.update(mode="remesh", surface=surface, method=method, origin=origin.tolist(),
                sites=len(raw.points), area=float(areas.sum()), scale=float(scale),
                reference_radii=radii(tri, sphere(1024)).tolist())
    cage = Cage(n, 0, [], edges, faces, xyz, source="remesh")
    return measure(cage, info, xyz)


def restore_remesh(data):
    """Rebuild the topology and remeasure the fit without opening the original file."""
    try:
        info = dict(data["import_info"])
        n = data["n"]
        xyz = np.asarray(data["initial_xyz"], dtype=float)
        offset = np.asarray(info["offset"], dtype=float)
        edges = [tuple(sorted((i-1, j-1))) for i, j in data["edges"]]
        if (type(n) is not int or n not in CATALOG or xyz.shape != (n, 3)
                or offset.shape != (3,) or not np.isfinite(xyz+offset).all()
                or len(edges) != n*3//2 or any(type(i) is not int for e in edges for i in e)
                or set(i for e in edges for i in e) != set(range(n))
                or info["method"] not in ("adaptive", "classical") or info["mode"] != "remesh"
                or info["surface"] not in ("mesh", "convex", "alpha") or type(info["sites"]) is not int
                or not all(isinstance(info[k], str) for k in ("filename", "sha256", "units", "selection"))
                or not all(type(info[k]) in (float, int) and np.isfinite(info[k]) and info[k] > 0
                           for k in ("scale", "area"))):
            raise ValueError("Invalid remesh data.")
        if info["method"] == "classical":
            if (type(info["template"]) is not int or not 1 <= info["template"] <= len(CATALOG[n])
                    or sorted(edges) != sorted(build(n, info["template"]).edges)):
                raise ValueError("Invalid template or edges.")
        if "shape" in info:
            from shapes import mesh, parameters, param_text
            key = info["shape"]
            values = parameters(key, info["parameters"])
            vertices, triangles = mesh(key, values)
            origin = np.asarray(info["origin"], dtype=float)
            stored = np.asarray(info["target_points"], dtype=float)
            if (info["surface"] != "mesh" or origin.shape != (3,) or stored.shape != vertices.shape
                    or not np.array_equal(info["target_cells"], triangles)
                    or not np.allclose(stored/info["scale"]+origin, vertices, atol=1e-8, rtol=0)):
                raise ValueError("Inconsistent library shape.")
            info.update(parameters=values, selection=param_text(key, values))
        if not np.isclose(info["scale"]**2 * info["area"], n*3*np.sqrt(3)*1.39**2/4):
            raise ValueError("Inconsistent remesh scale.")
        graph = nx.Graph()
        graph.add_nodes_from(range(n))
        graph.add_edges_from(edges)
        faces = validate(graph, n, extended=info["method"] == "adaptive")
        cage = Cage(n, 0, [], edges, faces, xyz, source="remesh")
        if "target_cells" in info or info["surface"] == "alpha":
            if info["method"] != "adaptive" or info["surface"] == "convex":
                raise ValueError("Inconsistent target surface.")
            if info["surface"] == "alpha" and not 0 < info["alpha_radius"] < np.inf:
                raise ValueError("Invalid alpha radius.")
            points = np.asarray(info["target_points"], dtype=float)
            cells = np.asarray(info["target_cells"])
            checked(points, cells)
            target = Surface(points[cells])
            if not np.isclose(target.area.sum(), info["area"]*info["scale"]**2):
                raise ValueError("Inconsistent target area.")
            return measure(cage, info, xyz+offset, target)
        return measure(cage, info, xyz+offset)
    except (TypeError, KeyError, IndexError, OverflowError, np.linalg.LinAlgError) as exc:
        raise ValueError("Invalid remeshed model.json") from exc
