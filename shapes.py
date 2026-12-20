"""Parametric target surfaces for MP Studio. Geometry only, before dynamics."""
from hashlib import sha256
from typing import NamedTuple

import numpy as np

from cage import CATALOG
from structure_io import obj_file


class Control(NamedTuple):
    label: str
    minimum: float
    maximum: float
    step: float
    default: float


# All dimensions are ratios or target units. The fitter sets one global scale.
SHAPES = {
    "sphere": {},
    "ellipsoid": {"length": Control("Length / width", 1., 3., .1, 1.8),
                  "height": Control("Height / width", .5, 1., .05, .85)},
    "capsule": {"aspect": Control("Length / diameter", 1.1, 4., .1, 2.5)},
    "banana": {"bend": Control("Bend (degrees)", 45, 230, 5, 190),
               "taper": Control("Tip asymmetry", 0., .35, .05, .15)},
    "star": {"tips": Control("Points", 3, 7, 1, 5),
             "depth": Control("Point depth", .1, .4, .02, .36)},
    "biconcave": {"center": Control("Center thickness factor", 1., 2., .05, 1.)},
    "helix": {"turns": Control("Turns", .75, 2., .05, 1.75),
              "pitch": Control("Pitch / tube diameter", 1.6, 3., .1, 2.6)},
    "u": {"arms": Control("Arm length / radius", 1., 5., .25, 3.75)},
}

NOTES = {
    "sphere": "A unit sphere. Adaptive fitting can break perfect symmetry. Use the catalogue for a specific group.",
    "ellipsoid": "An ellipsoid with semiaxes length, 1 and height. Adjust elongation and flattening separately.",
    "capsule": "A cylinder of radius 1 with two hemispherical caps. The length includes both caps.",
    "banana": "An arc of length 9.4 with a tapered round section. Bend sets its total angle. Asymmetry thickens one end.",
    "star": "A smooth 3D star with evenly spaced tips. Increasing depth sharpens the points and narrows the valleys.",
    "biconcave": "At factor 1 the profile follows Evans and Fung proportions. A larger factor thickens the center. Geometry only.",
    "helix": "A capped tube around an open helix. Pitch is the axial rise per turn in tube diameters. Use 180 or more nodes.",
    "u": "Two straight arms joined by a half-circle, with rounded ends. Arm length excludes the end caps.",
}
PROFILE_URL = "https://pmc.ncbi.nlm.nih.gov/articles/PMC4975752/"


def title(key):
    return "U-bend" if key == "u" else key.capitalize()


def parameters(key, values=None):
    if key not in SHAPES:
        raise ValueError("Unknown library shape.")
    if values is None:
        values = {}
    controls = SHAPES[key]
    if not isinstance(values, dict) or set(values)-controls.keys():
        raise ValueError("Parameters for "+key+" are "+(", ".join(controls) or "not needed")+".")
    result = {}
    for name, spec in controls.items():
        value = values.get(name, spec.default)
        if (type(value) not in (float, int) or not spec.minimum <= value <= spec.maximum
                or (name == "tips" and int(value) != value)):
            raise ValueError(f"{spec.label} must be between {spec.minimum} and {spec.maximum}.")
        result[name] = int(value) if name == "tips" else float(value)
    return result


def param_text(key, values):
    return "  ·  ".join(f"{SHAPES[key][k].label} {v:g}" for k, v in values.items()) or "Unit sphere"


def rings(key, p, t, a):
    """Coordinates of an open stack of rings closed by poles at t = +/-1."""
    cos, sin, pi = np.cos, np.sin, np.pi
    x, y = cos(a), sin(a)
    s, z = cos(t*pi/2), sin(t*pi/2)
    if key in ("sphere", "ellipsoid"):
        return p.get("length", 1)*s*x, s*y, p.get("height", 1)*z
    if key == "biconcave":
        # Evans-Fung profile, radius 3.9. Only ratios survive the conversion.
        h = .81*p["center"]+7.83*s**2-4.39*s**4
        return 3.9*s*x, 3.9*s*y, .5*z*h
    if key == "star":
        radius = 2.25*s*(1+p["depth"]*s**3*cos(p["tips"]*a))
        return radius*x, radius*y, 1.06*z
    if key == "banana":
        half = np.deg2rad(p["bend"])/2
        r = .86*np.sqrt(np.maximum(0, 1-t*t))*(1+p["taper"]*t)
        q = 4.7/half+r*x
        return q*sin(half*t), -q*cos(half*t), r*y
    if key == "capsule":
        u = t*p["aspect"]
        r = np.sqrt(np.maximum(0, 1-np.maximum(0, abs(u)-p["aspect"]+1)**2))
        return u, r*x, r*y
    if key == "u":
        radius = 2.
        distance = abs(t)*(radius*pi/2+p["arms"]+1)
        theta = np.sign(t)*np.minimum(distance/radius, pi/2)
        arm = np.maximum(0, distance-radius*pi/2)
        r = np.sqrt(np.maximum(0, 1-np.maximum(0, arm-p["arms"])**2))
        q = radius+r*x
        return q*sin(theta), arm-q*cos(theta), r*y
    # Unit tube. Continue along the end tangent to form hemispherical caps.
    radius, rise = 1.65, p["pitch"]/pi
    speed = np.hypot(radius, rise)
    half = pi*p["turns"]*speed
    distance = t*(half+1)
    theta = np.clip(distance, -half, half)/speed
    ext = distance-theta*speed
    r = np.sqrt(np.maximum(0, 1-ext**2))
    q = radius+r*x
    tangent = (ext*radius-r*y*rise)/speed
    return (rise*theta+(ext*rise+r*y*radius)/speed,
            q*cos(theta)-tangent*sin(theta), q*sin(theta)+tangent*cos(theta))


def mesh(key, values=None):
    p = parameters(key, values)
    rows, cols = 32, 32
    if key == "star":
        rows, cols = 20, p["tips"]*13
    elif key == "helix":
        rows, cols = int(np.ceil(36*p["turns"]))+10, 22
    elif key in ("banana", "u", "capsule"):
        rows, cols = 34, 24
    t = np.linspace(-1, 1, rows+1)[:, None]
    a = 2*np.pi*np.arange(cols)/cols
    grid = np.stack(np.broadcast_arrays(*rings(key, p, t, a)), axis=-1)
    poles = grid[[0, -1]].mean(axis=1)
    if key == "star":
        poles = grid[[0, -1], 0]
    points = np.vstack([poles[0], grid[1:-1].reshape(-1, 3), poles[1]])
    ids = np.arange(1, len(points)-1).reshape(-1, cols)
    ids = np.vstack((np.zeros(cols, int), ids, np.full(cols, len(points)-1)))
    i, j = ids[:-1], ids[1:]
    u, v = np.roll(i, -1, axis=1), np.roll(j, -1, axis=1)
    cells = np.stack((i, u, v, i, v, j), axis=-1).reshape(-1, 3)
    cells = cells[(cells[:, 0] != cells[:, 1]) & (cells[:, 1] != cells[:, 2])]
    return points, cells


def obj_bytes(key, p):
    points, cells = mesh(key, p)
    # Match the published Star.obj coordinates. Rounding can break edge-length ties.
    lines = [f"# MP Studio synthetic example {title(key)}"]
    fmt = "v %.9g %.9g %.9g" if key == "star" else "v %.10g %.10g %.10g"
    lines.extend(fmt % tuple(x) for x in points)
    lines.extend("f %d %d %d" % tuple(f) for f in cells+1)
    return ("\n".join(lines)+"\n").encode("ascii")


def build_shape(key, n=180, values=None):
    from remesh import fit_direct
    if type(n) is not int or n not in CATALOG:
        raise ValueError("Choose 20 or even N from 24 to 240.")
    p = parameters(key, values)
    data = obj_bytes(key, p)
    info = dict(filename=title(key)+".obj", sha256=sha256(data).hexdigest(),
                selection=param_text(key, p), units="target units", shape=key, parameters=p)
    return fit_direct(obj_file(data.decode("ascii"), arbitrary=True), info, n, "mesh")


def biconcave_profile(cage, xyz, info):
    """Compare center and rim on the fitted face fans in the original target frame."""
    center = .81*info["parameters"]["center"]
    # Stationary point of sqrt(1-u²)*(center+7.83*u²-4.39*u⁴), in q = u².
    q = min(np.roots([5*4.39, -3*7.83-4*4.39, 2*7.83-center]))
    peak = np.sqrt(1-q)*(center+7.83*q-4.39*q*q)
    radius = 3.9*np.sqrt(q)*info["scale"]
    angles = 2*np.pi*np.arange(32)/32
    queries = np.vstack(([0., 0.], radius*np.column_stack((np.cos(angles), np.sin(angles)))))
    points = xyz+np.asarray(info["origin"])*info["scale"]
    tri = np.array([[points[f].mean(axis=0), points[i], points[j]]
                    for f in cage.faces for i, j in zip(f, f[1:]+f[:1])])
    # Intersect vertical lines via barycentric coordinates in the xy plane.
    matrix = np.transpose(tri, (0, 2, 1)).copy()
    matrix[:, 2] = 1.
    valid = abs(np.linalg.det(matrix)) > 1e-10
    w = np.linalg.inv(matrix[valid]) @ np.column_stack((queries, np.ones(33))).T
    heights = np.einsum("ij,ijk->ik", tri[valid, :, 2], w)
    thickness = []
    for z, inside in zip(heights.T, (w.min(axis=1) >= -1e-8).T):
        hits = np.sort(z[inside])
        if np.count_nonzero(np.diff(hits) > 1e-6) != 1:
            return dict(target_ratio=float(center/peak), fit_ratio=None)
        thickness.append(hits[-1]-hits[0])
    rim = float(np.mean(thickness[1:]))
    return dict(target_ratio=float(center/peak), fit_ratio=float(thickness[0]/rim),
                center_sigma=float(thickness[0]), rim_sigma=rim, ring_radius_sigma=float(radius))
