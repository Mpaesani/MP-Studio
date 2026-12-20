"""Read coordinates and connectivity only. Never run directives from a structure."""
from collections import defaultdict
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
import re

import networkx as nx
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation


class ComponentRequired(ValueError):
    def __init__(self, names):
        self.names = sorted(names)
        super().__init__("Multiple PDB candidates. Specify one HET residue with --component. "
                         + ", ".join(self.names[:8]))


@dataclass
class Structure:
    points: dict
    bonds: list
    method: str
    selection: str
    units: str = "file units"
    faces: tuple = ()


def add_point(points, key, xyz):
    if key <= 0 or key in points or len(xyz) != 3:
        raise ValueError("Check atom IDs and XYZ columns.")
    points[key] = [float(x) for x in xyz]


def xyz_file(text):
    lines = text.splitlines()
    count = int(lines[0])
    rows = [line.split() for line in lines[2:] if line.strip()]
    if len(rows) != count:
        raise ValueError("Expected one XYZ frame with count and comment lines.")
    points = {}
    for i, row in enumerate(rows, 1):
        add_point(points, i, row[1:4])
    return Structure(points, [], "coordinates", "One XYZ frame")


def pdb_file(text, component=None):
    """Use PDB serials, single residues or complete connected cages."""
    points, residue, bonds = {}, {}, set()
    het = defaultdict(set)
    models = 0
    active = True
    for line in text.splitlines():
        record = line[:6].strip()
        if record == "MODEL":
            models += 1
            active = models == 1
        elif record == "ENDMDL":
            active = False
        elif record in ("HETATM", "ATOM") and active:
            if line[16] not in (" ", "A"):
                continue
            key = int(line[6:11])
            add_point(points, key, (line[30:38], line[38:46], line[46:54]))
            name = f"{line[17:20].strip()}:{line[21].strip() or '-'}:{line[22:27].strip()}"
            residue[key] = name
            if record == "HETATM":
                het[name].add(key)
        elif record == "CONECT":
            a = int(line[6:11])
            for i in range(11, 31, 5):
                if line[i:i+5].strip():
                    bonds.add(tuple(sorted((a, int(line[i:i+5])))))
    if not points:
        raise ValueError("PDB contains no readable atoms.")
    graph = nx.Graph()
    graph.add_nodes_from(points)
    graph.add_edges_from(bonds)
    components = [c for c in nx.connected_components(graph)
                  if len(c) >= 20 and c <= points.keys() and all(graph.degree[v] == 3 for v in c)]
    choices = {k: v for k, v in het.items() if len(v) >= 20}
    if component is not None:
        if component not in choices:
            raise ValueError("Select an available HET residue, e.g. 60C:A:101.")
        selected = choices[component]
    elif len(components) == 1:
        selected = components[0]
    elif len(components) > 1 or len(choices) > 1:
        if not choices:
            raise ValueError("Multiple disconnected networks. Provide one cage at a time.")
        raise ComponentRequired(choices)
    elif len(choices) == 1:
        selected = next(iter(choices.values()))
    else:
        selected = set(points)
    if any((a in selected) != (b in selected) for a, b in bonds):
        raise ValueError("CONECT refers to atoms outside the selected structure.")
    edges = sorted((a, b) for a, b in bonds if a in selected)
    labels = sorted({residue[k] for k in selected})
    name = labels[0] if len(labels) == 1 else f"{len(labels)} residues"
    info = (f"{name} · {len(selected)} of {len(points)} atoms · "
            f"{len(points)-len(selected)} excluded · first model · altLoc blank/A")
    return Structure({k: points[k] for k in sorted(selected)}, edges,
                     "PDB CONECT" if edges else "coordinates", info, "Å")


def lammps_file(text):
    sections = defaultdict(list)
    section = style = ""
    counts, bounds = {}, {}
    for line in text.splitlines()[1:]:
        data, _, comment = line.partition("#")
        row = data.split()
        if not row:
            continue
        if row[0][0].isalpha():
            section = row[0]
            if section == "Atoms":
                style = comment.strip().lower()
        elif section in ("Atoms", "Bonds"):
            sections[section].append(row)
        elif not section and len(row) == 2 and row[1] in ("atoms", "bonds"):
            counts[row[1]] = int(row[0])
        elif not section and len(row) == 4 and row[2] in ("xlo", "ylo", "zlo"):
            bounds[row[2][0]] = float(row[1])-float(row[0])
        elif not section and row[-3:] == ["xy", "xz", "yz"]:
            raise ValueError("Unwrap triclinic coordinates before import.")
    atoms = sections["Atoms"]
    if not atoms or len(atoms) != counts.get("atoms") or len(sections["Bonds"]) != counts.get("bonds", 0):
        raise ValueError("LAMMPS atom or bond count disagrees with the data sections.")
    if not style:
        style = {5: "atomic", 6: "bond", 7: "full", 8: "atomic",
                 9: "bond", 10: "full"}.get(len(atoms[0]))
    layouts = {"atomic": (2, 5), "bond": (3, 6), "angle": (3, 6), "charge": (3, 6),
               "molecular": (3, 6), "full": (4, 7), "hybrid dipole ellipsoid bond": (2, 12)}
    if style not in layouts:
        raise ValueError("Unsupported LAMMPS Atoms style. Use atom_style bond or full.")
    start, width = layouts[style]
    points = {}
    unwrapped = False
    for row in atoms:
        if len(row) not in (width, width+3):
            raise ValueError("Unexpected LAMMPS atom columns. Check the Atoms style.")
        xyz = np.asarray(row[start:start+3], dtype=float)
        if len(row) == width+3 and any(map(int, row[-3:])):
            if len(bounds) != 3:
                raise ValueError("Image flags require orthogonal box lengths.")
            xyz += [int(flag)*bounds[axis] for flag, axis in zip(row[-3:], "xyz")]
            unwrapped = True
        add_point(points, int(row[0]), xyz)
    edges = [(int(r[2]), int(r[3])) for r in sections["Bonds"]]
    detail = f"Atoms # {style}" + (" · unwrapped with image flags" if unwrapped else "")
    return Structure(points, edges, "LAMMPS Bonds" if edges else "coordinates", detail)


def mesh_structure(points, faces, lines, label):
    edges = set()
    for path in lines + [f+[f[0]] for f in faces]:
        edges.update(tuple(sorted(pair)) for pair in zip(path, path[1:]))
    return Structure(points, sorted(edges), "polygon edges" if edges else "coordinates",
                     label, faces=tuple(faces))


def obj_file(text, arbitrary=False):
    points, faces, lines = {}, [], []
    for line in text.splitlines():
        row = line.partition("#")[0].split()
        if not row:
            continue
        if row[0] == "v":
            add_point(points, len(points)+1, row[1:4])
        elif row[0] in ("l", "f"):
            indices = [int(x.split("/")[0]) for x in row[1:]]
            indices = [i if i >= 0 else len(points)+1+i for i in indices]
            if row[0] == "f":
                if len(indices) < 3 or (not arbitrary and len(indices) not in (5, 6)):
                    raise ValueError("OBJ faces must be pentagons or hexagons. No automatic remeshing.")
                faces.append(indices)
            else:
                if len(indices) < 2:
                    raise ValueError("Incomplete OBJ line.")
                lines.append(indices)
    return mesh_structure(points, faces, lines, "OBJ vertices and polygon or line indices")


def wrl_file(text, arbitrary=False):
    """Flat VRML 2 cylinder networks (JSV) or one explicit IndexedFaceSet."""
    text = re.sub(r"#[^\n]*", "", text)
    if re.search(r"\b(?:scale|scaleOrientation|center|USE)\b", text):
        raise ValueError("Bake nested VRML transforms before importing.")
    if "IndexedFaceSet" in text:
        xyz = re.findall(r"\bpoint\s*\[([^\]]*)\]", text)
        indices = re.findall(r"\bcoordIndex\s*\[([^\]]*)\]", text)
        if len(xyz) != 1 or len(indices) != 1 or re.search(r"\b(?:Transform|Cylinder)\b", text):
            raise ValueError("Use one untransformed VRML IndexedFaceSet.")
        pos = np.asarray(xyz[0].replace(",", " ").split(), dtype=float).reshape(-1, 3)
        faces, face = [], []
        for i in map(int, indices[0].replace(",", " ").split()+["-1"]):
            if i == -1:
                if face:
                    faces.append(face)
                    face = []
            else:
                face.append(i+1)
        if not faces or any(len(f) < 3 or (not arbitrary and len(f) not in (5, 6)) for f in faces):
            raise ValueError("VRML faces must be pentagons or hexagons.")
        return mesh_structure(dict(enumerate(pos.tolist(), 1)), faces, [], "VRML IndexedFaceSet")

    chunks = re.split(r"\bTransform\s*\{", text)[1:]
    if not chunks or len(chunks) != len(re.findall(r"\bCylinder\s*\{", text)):
        raise ValueError("Expected flat VRML cylinder transforms as in JSV.")
    def field(chunk, name, size):
        match = re.search(r"\b"+name+r"\s+([+\-0-9eE.,\s]+)", chunk)
        if not match:
            raise ValueError(f"Missing VRML {name}.")
        return [float(v) for v in match[1].replace(",", " ").split()[:size]]
    ends, heights = [], []
    for chunk in chunks:
        if chunk.count("Cylinder") != 1:
            raise ValueError("Expected exactly one cylinder per transform.")
        center = np.array(field(chunk, "translation", 3))
        axis = np.array(field(chunk, "rotation", 4))
        h, = field(chunk, "height", 1)
        norm = np.linalg.norm(axis[:3])
        if norm <= 0 or h <= 0 or len(center) != 3 or len(axis) != 4:
            raise ValueError("Invalid cylinder dimensions or rotation.")
        half = Rotation.from_rotvec(axis[:3]*axis[3]/norm).apply([0, h/2, 0])
        ends.extend((center-half, center+half))
        heights.append(h)
    ends = np.array(ends)
    tol = float(np.median(heights)*1e-4)
    tree = cKDTree(ends)
    nearby = tree.query_ball_point(ends, tol)
    if any(len(s) != 3 for s in nearby):
        raise ValueError("Expected three coincident cylinder ends per node.")
    clusters = sorted({tuple(sorted(s)) for s in nearby})
    if len(clusters)*3 != len(ends):
        raise ValueError("Ambiguous cylinder endpoint clusters.")
    ids = {i: k for k, group in enumerate(clusters, 1) for i in group}
    points = {k: ends[list(group)].mean(axis=0).tolist() for k, group in enumerate(clusters, 1)}
    edges = [(ids[i], ids[i+1]) for i in range(0, len(ends), 2)]
    return Structure(points, edges, "VRML cylinders",
                     f"{len(edges)} cylinders · merge radius {tol:.6g} file units")


def pdb_shape(text, chain):
    atoms, hetero = {}, {}
    for line in text.splitlines():
        record = line[:6].strip()
        if record == "ENDMDL":
            break
        if record not in ("ATOM", "HETATM") or line[16] not in (" ", "A"):
            continue
        if chain and (line[21].strip() or "-") != chain:
            continue
        element = line[76:78].strip() or line[12:16].strip().lstrip("0123456789")[:1]
        if element.upper() in ("H", "D") or line[17:20].strip() in ("HOH", "WAT", "DOD"):
            continue
        add_point(atoms if record == "ATOM" else hetero, int(line[6:11]),
                  (line[30:38], line[38:46], line[46:54]))
    if not (atoms or hetero):
        raise ValueError("No heavy atoms found. Check the PDB chain.")
    label = ("ATOM" if atoms else "HETATM") + (" chain "+chain if chain else " all chains")
    return Structure(atoms or hetero, [], "coordinates", label, "Å")


def read_structure(path, component=None, *, arbitrary=False):
    path = Path(path)
    readers = {".xyz": xyz_file, ".obj": obj_file, ".wrl": wrl_file, ".vrml": wrl_file,
               ".data": lammps_file, ".lmp": lammps_file, ".lammps": lammps_file, ".pdb": pdb_file}
    reader = readers.get(path.suffix.lower())
    if not reader:
        raise ValueError("Choose a PDB, XYZ, LAMMPS data, OBJ or WRL file.")
    if component and reader != pdb_file:
        raise ValueError("Component selection applies to PDB files only.")
    raw = path.read_bytes()
    text = raw.decode("utf-8-sig")
    try:
        if reader == pdb_file:
            model = (pdb_shape if arbitrary else pdb_file)(text, component)
        elif reader in (obj_file, wrl_file):
            model = reader(text, arbitrary)
        else:
            model = reader(text)
    except (IndexError, OverflowError) as exc:
        raise ValueError("Incomplete structure. Check columns and format.") from exc
    return model, {"filename": path.name, "sha256": sha256(raw).hexdigest(),
                   "method": model.method, "selection": model.selection, "units": model.units}
