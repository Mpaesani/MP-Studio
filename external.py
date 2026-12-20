"""Convert an external cage to reduced units without changing its shape."""
from dataclasses import replace
from collections import Counter
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.spatial import cKDTree

from cage import Cage, validate
from properties import properties
from structure_io import read_structure


def aligned_rmsd(reference, current):
    """Fixed bead correspondence, optimal proper rotation, no fitted scale."""
    a = reference - reference.mean(axis=0)
    b = current - current.mean(axis=0)
    u, _, vt = np.linalg.svd(a.T @ b)
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    return float(np.sqrt(np.mean(np.sum((a @ u @ vt-b)**2, axis=1))))


def infer_edges(points):
    distances, neighbors = cKDTree(points).query(points, k=5)
    if np.any(distances[:, 4] <= 1.10*distances[:, 3]):
        raise ValueError("Ambiguous neighbors. Supply explicit bonds or polygon faces.")
    outgoing = {(i, int(j)) for i, row in enumerate(neighbors) for j in row[1:4]}
    if any((j, i) not in outgoing for i, j in outgoing):
        raise ValueError("Three nearest neighbors are not reciprocal. Supply explicit bonds.")
    return sorted((i, j) for i, j in outgoing if i < j)


def distances(xyz, edges):
    i, j = np.asarray(edges).T
    lengths = np.linalg.norm(xyz[i]-xyz[j], axis=1)
    # Self plus three bonded neighbors can occupy at most four slots.
    d, near = cKDTree(xyz).query(xyz, k=5)
    neighbors = [{k} for k in range(len(xyz))]
    for a, b in edges:
        neighbors[a].add(b)
        neighbors[b].add(a)
    minimum = min(value for k, row in enumerate(near) for value, v in zip(d[k], row)
                  if v not in neighbors[k])
    return dict(min_bond=float(lengths.min()), mean_bond=float(lengths.mean()),
                max_bond=float(lengths.max()), min_nonbonded=float(minimum))


def compatible(stats):
    return stats["min_bond"] >= 1.1 and stats["max_bond"] < 1.6 and stats["min_nonbonded"] >= 1.9


def rescale(cage, mode):
    """Always start from the original positions to avoid accumulating error."""
    if cage.source == "remesh":
        raise ValueError("A remeshed surface has a fitted scale.")
    if mode not in ("auto", "original", "mp"):
        raise ValueError("Choose auto, original or mp scaling.")
    info = dict(cage.import_info)
    points = np.array(info["coordinates"], dtype=float)
    raw = distances(points, cage.edges)
    keep = mode == "original" or (mode == "auto" and info["method"] == "LAMMPS Bonds"
                                   and compatible(raw))
    s = 1. if keep else 1.39/raw["mean_bond"]
    origin = points.mean(axis=0)
    xyz = (points-origin)*s
    stats = distances(xyz, cage.edges)
    info.update(origin=origin.tolist(), scale=s, mode="original" if keep else "mp",
                original=raw, initial=stats, compatible=compatible(stats),
                fidelity_rmsd_sigma=aligned_rmsd(points*s, xyz))
    return replace(cage, xyz=xyz, import_info=info)


def checked_cage(points, edges, info, mode, supplied_faces=()):
    n = len(points)
    if n < 20 or n % 2 or n == 22:
        raise ValueError("A classical MP needs 20 or an even number of at least 24 nodes.")
    if points.shape != (n, 3) or not np.isfinite(points).all():
        raise ValueError("Expected finite 3D coordinates for every node.")
    if np.linalg.matrix_rank(points-points.mean(axis=0)) < 3 or len(np.unique(points, axis=0)) != n:
        raise ValueError("Overlapping nodes or a flat structure cannot form a closed MP.")
    if not edges:
        if info["method"] != "coordinates":
            raise ValueError("Missing connectivity.")
        edges = infer_edges(points)
        info["method"] = "reciprocal neighbors"
    if any(len(edge) != 2 or any(type(i) is not int or i < 0 or i >= n for i in edge)
           for edge in edges):
        raise ValueError("Invalid bond endpoint.")
    edges = sorted(tuple(sorted(pair)) for pair in edges)
    if len(set(edges)) != len(edges) or len(edges)*2 != 3*n:
        raise ValueError(f"Expected {3*n//2} distinct bonds for {n} nodes. Check missing or duplicate bonds.")
    graph = nx.Graph()
    graph.add_nodes_from(range(n))
    graph.add_edges_from(edges)
    faces = validate(graph, n)
    if supplied_faces:
        def cycles(fs):
            return {frozenset(tuple(sorted(e)) for e in zip(f, f[1:]+f[:1])) for f in fs}
        if len(faces) != len(supplied_faces) or cycles(faces) != cycles(supplied_faces):
            raise ValueError("File polygons disagree with the closed cage embedding.")
    info.update(coordinates=points.tolist())
    cage = Cage(n, 0, [], edges, faces, points, source="external", import_info=info)
    cage = rescale(cage, mode)
    return cage, properties(cage)


def load_external(path, mode="auto", component=None):
    raw, info = read_structure(path, component)
    ids = sorted(raw.points)
    mapping = {key: i for i, key in enumerate(ids)}
    info["node_ids"] = ids
    points = np.asarray([raw.points[key] for key in ids], dtype=float)
    try:
        edges = [(mapping[a], mapping[b]) for a, b in raw.bonds]
        faces = [[mapping[k] for k in f] for f in raw.faces]
    except KeyError as exc:
        raise ValueError(f"Unknown atom or vertex ID {exc}.") from None
    return checked_cage(points, edges, info, mode, faces)


def restore_external(data):
    """Revalidate the graph, scaling and derived metrics from saved source points."""
    try:
        saved = data["import_info"]
        keys = ("filename", "sha256", "method", "selection", "units", "node_ids")
        info = {key: saved[key] for key in keys}
        ids = info["node_ids"]
        if (not all(isinstance(info[k], str) for k in keys[:-1])
                or not all(type(v) is int and v > 0 for v in ids)
                or len(set(ids)) != len(ids) or len(ids) != data["n"]
                or len(saved["coordinates"]) != data["n"] or saved["mode"] not in ("mp", "original")):
            raise ValueError("Invalid source data")
        edges = [(a-1, b-1) for a, b in data["edges"]]
        if not edges:
            raise ValueError("No edges")
        cage, props = checked_cage(np.asarray(saved["coordinates"], dtype=float), edges, info, saved["mode"])
        if props["point_group"] != data["point_group"]:
            raise ValueError("Point group mismatch")
        return cage, props
    except (TypeError, KeyError, IndexError, OverflowError) as exc:
        raise ValueError("Invalid external model.json") from exc


def face_counts(cage):
    counts = Counter(map(len, cage.faces))
    return "  ·  ".join(f"F{k} = {counts[k]}" for k in sorted(counts))


def fit_explanation(cage):
    d = cage.import_info
    desc = ("Convex hull of the selected points. This bridges gaps and fills dents, holes and cavities."
            if d["surface"] == "convex" else
            "Closed polygon surface. Each ray from the vertex mean must meet the surface once.")
    direct = "target_cells" in d
    if direct:
        desc = ("Direct fit to a closed, connected mesh. Deep bends are allowed. "
                "The shell must have no through holes or self-intersections.")
        if d["surface"] == "alpha":
            desc = (f"Alpha surface from points. Selected radius {d['alpha_radius']:.5g} {d['units']}. "
                    "Keep small-circumsphere tetrahedra and check for one closed boundary. "
                    "The inferred surface can bridge gaps or round corners.")
    if d["filename"].lower().endswith(".pdb"):
        desc += (" First model, blank/A alternate locations, heavy ATOM sites, falling back to HETATM "
                 "when absent. Excludes water. No atomic radii.")
    source = (f"{d['filename']} · {d['selection']} · {d['sites']} sites. {desc} "
              "Only the shape is used. There is no atom-to-bead mapping or chemical model.")
    if "shape" in d:
        from shapes import NOTES, PROFILE_URL, title
        source = (f"{title(d['shape'])} · {d['selection']}. {NOTES[d['shape']]} "
                  "The target is exported as target.obj. Dimensions are rescaled to MP units.")
        if d["shape"] == "biconcave":
            source += (" With u = r/3.9 and center factor f, the total thickness is "
                       "√(1−u²) (0.81 f + 7.83 u² − 4.39 u⁴). " + PROFILE_URL)
    if direct:
        method = (f"Split or collapse edges until the surface has {cage.n//2+2} vertices. "
                  f"Improve spacing on the mesh. Its {cage.n} triangles give one bead each. "
                  "Shared triangle sides give three bonds per bead. Ring sizes can vary.")
    elif d["method"] == "adaptive":
        method = ("Start with N/2 + 2 sites. Move each toward the mean of its nearest surface samples "
                  "and project back, 24 times. Triangulate their unit directions. Place a bead per "
                  "triangle and link triangles sharing an edge. Ring sizes can vary.")
    else:
        method = (f"Use MP{cage.n} catalogue isomer {d['template']}. Stretch the seed along the "
                  "surface principal directions and project it onto the target. Keep its 5/6 rings.")
    topology = ("Three bonds per bead give 2E = 3N. A planar, 3-connected spherical cage satisfies "
                "N − E + F = 2 and Σₖ(6−k) Fₖ = 12. " + face_counts(cage) +
                ". Symmetry refers to the graph. The fitted coordinates can break that symmetry.")
    if not cage.classical:
        topology += " Extended cage. Fullerene isomer counts and IPR do not apply."
    scale = ("A is the target area. A flat hexagonal net uses 3√3 b²/4 per bead. "
             f"With b = 1.39 σ, s = √(3√3 N b² / 4A) = {d['scale']:.6g} σ per {d['units']}. "
             "Six fits balance bond and face distances against radial targets, penalizing "
             "close contacts and folds. This is a geometric fit before MD.")
    error = ("Compare rays from the same center through both triangle meshes. For 1,024 directions, "
             "ε = √[Σ(rMP − rtarget)² / Σrtarget²]. Lower is closer. This measures the chosen "
             f"envelope only. ε = {d['relative_error']:.2%}, RMS {d['fidelity_rmsd_sigma']:.4f} σ, "
             f"largest sampled gap {d['peak_error_sigma']:.4f} σ. Check retention separately after MD.")
    if direct:
        scale = (f"Match target area A to a hexagonal net with b = 1.39 σ. "
                 f"s = √(3√3 N b² / 4A) = {d['scale']:.6g} σ per {d['units']}. "
                 "Eight geometric fits use closest points and local surface samples. "
                 "The target is removed before LAMMPS starts. The shell can deform freely.")
        error = ("Sample 1,024 points by area on each surface. Measure each distance d to the closest "
                 "point on the other mesh. Divide √mean(d²) by the RMS radius of the target samples. "
                 f"Error {d['relative_error']:.2%}, RMS {d['fidelity_rmsd_sigma']:.4f} σ, "
                 f"largest sampled gap {d['peak_error_sigma']:.4f} σ. Compare to the selected surface only.")
    if d.get("shape") == "biconcave":
        t = d["thickness"]
        error += f"\nCenter / rim thickness · target {t['target_ratio']:.3f}. "
        if t["fit_ratio"] is None:
            error += "Ambiguous cross section. Try a higher resolution."
        else:
            error += (f"Initial fit {t['fit_ratio']:.3f}. Center {t['center_sigma']:.3f} σ. "
                      f"Mean rim {t['rim_sigma']:.3f} σ over 32 cuts at the target peak radius.")
    return [("Source", source), ("Connectivity", method), ("Topology", topology),
            ("Scale", scale), ("Shape fidelity", error)]


def explanation(cage=None, retention=None):
    """The same short, file-specific theory in the GUI and the exported recipe."""
    info = cage.import_info if cage else None
    if cage and cage.source == "remesh":
        return fit_explanation(cage) + diagnostics(info, retention)
    sections = []
    if info:
        sections.append(("Source", f"{info['filename']}\n{info['selection']}\n"
                         f"{info['method']} · {info['units']}. Each selected site becomes one MP bead. "
                         "Chemical identity and bond orders are discarded."))
    method = info["method"] if info else ""
    if method == "VRML cylinders":
        how = ("Cylinder ends are c ± R(0, h/2, 0), using center c, height h and rotation R. "
               "Average triples of endpoints within 0.0001 × median height. Each cylinder gives one bond.")
    elif method == "reciprocal neighbors":
        how = ("No bonds supplied. Connect each node to its three nearest neighbors only if all choices "
               "are mutual and d₄ > 1.10 d₃ at every node. This is a geometric inference.")
    elif method == "PDB CONECT":
        how = ("Use the selected PDB serial numbers and CONECT records. Repeated and reverse entries "
               "give a single undirected edge. Ignore atoms outside the selected component.")
    elif method == "LAMMPS Bonds":
        how = ("Read atom IDs and coordinates, then keep every Bonds connection. "
               "Apply orthogonal image flags when supplied. Force fields come from Studio.")
    elif method == "polygon edges":
        how = ("Join consecutive polygon vertices and close each ring. Shared edges count once. "
               "Check the supplied rings against the faces of the reconstructed graph.")
    else:
        how = ("Import keeps the bonds of a PDB, XYZ, LAMMPS data, OBJ or WRL cage. For point clouds "
               "it tests reciprocal nearest neighbors. Choose Remesh for a new shell at a different "
               "resolution. Adaptive remeshing allows other ring sizes. Classical keeps 5/6 rings.")
    sections.append(("Connectivity", how))
    text = ("Three bonds per node give 2E = 3N. For a closed spherical graph, N − E + F = 2. "
            "With only five- and six-sided faces, 5F₅ + 6F₆ = 2E. Thus F₅ = 12 and F₆ = N/2 − 10. "
            "More generally Σₖ(6−k) Fₖ = 12. Studio checks planarity, 3-connectivity and every face.")
    if info:
        text += f"\nHere N = {cage.n}, E = {len(cage.edges)}, F₅ = 12, F₆ = {cage.n//2-10}."
    sections.append(("Topology", text))
    text = ("xᵢ = s (pᵢ − p̄). Center the source points pᵢ. Keep s = 1 for original units or "
            "use s = 1.39 / mean bond length for MP units. Only one scale factor is used.")
    if info:
        text += f"\nSource mean {info['original']['mean_bond']:.6g} {info['units']}. Scale s = {info['scale']:.7g}."
    sections.append(("Scale", text))
    text = ("Compare the initial MP to the selected source after unit conversion and rigid alignment. "
            "RMSD = √(Σᵢ |Δxᵢ|² / N). Zero is expected for a preserved geometry. "
            "This test cannot validate the inferred bonds.")
    if info:
        text += f"\nRMSD = {info['fidelity_rmsd_sigma']:.3g} σ."
    sections.append(("Shape fidelity", text))
    return sections + diagnostics(info, retention)


def diagnostics(info, retention):
    sections = []
    text = ("Studio checks 1.10 σ ≤ bond < 1.60 σ and nonbonded separation ≥ 1.90 σ. "
            "The FENE limit is 1.80 σ. Passing these checks does not prove stability.")
    if info:
        d = info["initial"]
        text += (f"\nBonds {d['min_bond']:.4f} to {d['max_bond']:.4f} σ. "
                 f"Mean {d['mean_bond']:.4f} σ. Closest nonbonded pair {d['min_nonbonded']:.4f} σ.")
    sections.append(("Compatibility", text))
    text = ("Compare each sampled frame to the initial MP. Center both and minimize RMSD by a proper "
            "rotation (Kabsch), keeping bead IDs and scale fixed. RMSD/Rg₀ measures relative change. "
            "It includes thermal fluctuations.")
    if retention:
        text += (f"\nFinal RMSD {retention['final_rmsd_sigma']:.4f} σ. "
                 f"Mean {retention['mean_rmsd_sigma']:.4f} σ. Final RMSD/Rg₀ {retention['final_relative']:.2%}.")
    else:
        text += "\nRequires a quick run."
    sections.append(("Shape retention", text))
    return sections


def write_recipe(folder, cage):
    sections = explanation(cage)
    text = "\n\n".join(f"{head}\n{body}" for head, body in sections)
    mapping = ("model.json stores initial_xyz, the centering offset and 1,024 reference_radii. "
               "See radial_profile.csv for the target, fit and signed error on each ray."
               if cage.source == "remesh" else
               "model.json maps bead i to import_info.node_ids[i−1]. See import_info.coordinates "
               "for source positions.")
    if "target_cells" in cage.import_info:
        mapping = ("model.json stores the reference mesh in reduced units and the centering offset. "
                   "surface_profile.csv contains 1,024 samples per direction. from_fit = 0 starts "
                   "on the target and 1 starts on the fitted shell. All coordinates are in σ.")
    text += ("\n\nSource SHA-256\n" + cage.import_info["sha256"] +
             "\n\n" + mapping + " For a run see retention.csv and summary.json.\n\n"
             "MP model  https://doi.org/10.1063/5.0232274\n"
             "Fullerene topology  https://doi.org/10.1002/wcms.1207\n"
             "Kabsch alignment  https://doi.org/10.1107/S0567739476001873\n"
             "PDB connectivity  https://www.wwpdb.org/documentation/file-format-content/format33/sect10.html\n")
    (Path(folder)/"import_recipe.txt").write_text(text, encoding="utf-8")
