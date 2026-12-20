"""Generate three closed demonstration surfaces in arbitrary length units."""
from pathlib import Path

import numpy as np


def bent(t, angle, banana):
    # Sweep a round section along an arc. Add straight arms for the U.
    if banana:
        theta = 1.65*t
        radius = .86*np.sqrt(max(0., 1-t*t))*(1+.16*t)
        r, y = 2.85, 0
    else:
        r = 1.85
        length = abs(t)*(np.pi*r/2+3.45+.92)
        theta = np.sign(t)*min(length/r, np.pi/2)
        arm = max(0., length-np.pi*r/2)
        y = arm
        radius = np.sqrt(max(0., .92**2-max(0., arm-3.45)**2))
    q = r+radius*np.cos(angle)
    return [q*np.sin(theta), y-q*np.cos(theta), radius*np.sin(angle)]


def star(t, angle):
    s = np.cos(t*np.pi/2)
    radius = 2.25*s*(1+.36*s**3*np.cos(5*angle))
    return [radius*np.cos(angle), radius*np.sin(angle), 1.06*np.sin(t*np.pi/2)]


def generate(name, rows=34, cols=24):
    if name == "Star":
        rows, cols = 20, 65
    points, faces = [], []
    rings = []
    for i, t in enumerate(np.linspace(-1, 1, rows+1)):
        ring = []
        for angle in 2*np.pi*np.arange(1 if i in (0, rows) else cols)/cols:
            ring.append(len(points)+1)
            points.append(star(t, angle) if name == "Star" else bent(t, angle, name == "Banana"))
        rings.append(ring)
    for lower, upper in zip(rings, rings[1:]):
        for k in range(cols):
            a, b = lower[k % len(lower)], lower[(k+1) % len(lower)]
            c, d = upper[k % len(upper)], upper[(k+1) % len(upper)]
            if a != b:
                faces.append((a, b, d))
            if c != d:
                faces.append((a, d, c))
    return points, faces


if __name__ == "__main__":
    for name in ("Banana", "Star", "U"):
        points, faces = generate(name)
        path = Path(__file__).resolve().parents[1]/"examples"/(name+".obj")
        with path.open("w", encoding="ascii") as out:
            print("# MP Studio synthetic example", name, file=out)
            for x, y, z in points:
                print(f"v {x:.9g} {y:.9g} {z:.9g}", file=out)
            for face in faces:
                print("f", *face, file=out)
        with path.with_suffix(".xyz").open("w", encoding="ascii") as out:
            print(len(points), file=out)
            print(name, file=out)
            for p in points:
                print("X", *(str(float(f"{x:.9g}")) for x in p), file=out)
