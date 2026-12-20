"""Orthographic preview and data plots. Colors refer to edges in energy mode."""
from functools import lru_cache

import numpy as np
from PIL import Image, ImageDraw
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.colors import LinearSegmentedColormap

from properties import principal_axes, radial_distances

HEAT = LinearSegmentedColormap.from_list("MP", ["#362051", "#902854", "#d74a26", "#f69014", "#ffcb4d"])
ACCENT = "#b64906"
INK = "#262734"
VIEWS = ("Original MP", "Pentagons", "Radial distance", "Equivalent faces", "Symmetry axes")
RADIAL = LinearSegmentedColormap.from_list("radius", ["#126182", "#57bbbf", "#ffe4a3", "#ec812a", "#a52b11"])


@lru_cache(maxsize=512)
def bead(radius, tint=None):
    y, x = np.mgrid[-radius:radius+1, -radius:radius+1] / radius
    rho = x*x+y*y
    z = np.sqrt(np.clip(1-rho, 0, 1))
    brightness = np.clip(-.44*x-.62*y+.63*z, 0, 1)
    rgb = np.array([145, 75, 4]) + brightness[..., None]*[108, 91, 4]
    rgb += np.exp(-((x+.27)**2+(y+.37)**2)*10)[..., None]*[25, 38, 99]
    if tint is not None:
        rgb = (.64+.41*brightness[..., None])*np.asarray(tint)
        rgb += np.exp(-((x+.27)**2+(y+.37)**2)*12)[..., None]*65
    return Image.fromarray(np.dstack((rgb.clip(0, 255), (rho <= 1)*255)).astype("uint8"))


def shape_preview(key, parameters, size):
    """Shade the actual parametric target independently of the fitted bead count."""
    from shapes import mesh
    points, faces = mesh(key, parameters)
    points -= points.mean(axis=0)
    pitch = 1.06 if key == "biconcave" else .45
    s, c = np.sin(pitch), np.cos(pitch)
    points = points @ np.array([[1, 0, 0], [0, -c, s], [0, s, c]])
    tri = points[faces]
    normal = np.cross(tri[:, 1]-tri[:, 0], tri[:, 2]-tri[:, 0])
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    if np.sum(normal*tri.mean(axis=1)) < 0:
        normal *= -1
    light = np.clip(normal @ [-.38, -.56, .73], 0, 1)
    color = [179, 68, 6]+light[:, None]*[75, 102, 14]+(light**5)[:, None]*[0, 37, 91]
    w, h = 2*size[0], 2*size[1]
    image = Image.new("RGB", (w, h), "white")
    draw = ImageDraw.Draw(image)
    xy = points[:, :2]
    zoom = .90*min(np.array([w, h])/np.ptp(xy, axis=0))
    xy = (xy-(xy.max(axis=0)+xy.min(axis=0))/2)*zoom+[w/2, h/2]
    pixels = xy.round().astype(int)[faces].reshape(-1, 6).tolist()
    colors = color.astype(int).tolist()
    for i in np.argsort(tri[:, :, 2].mean(axis=1)):
        draw.polygon(pixels[i], fill=tuple(colors[i]))
    return image.resize(size, Image.Resampling.LANCZOS)


def particle(cage, result=None, yaw=0.25, pitch=-0.3, size=(720, 520), heat=False,
             axes=False, *, mode="Original MP", family=(), selected=None,
             poles=(), hit_map=None):
    scale = 2
    w, h = [int(x*scale) for x in size]
    image = Image.new("RGB", (w, h), "white")
    draw = ImageDraw.Draw(image)
    pos = cage.xyz if result is None else result["xyz"]
    pos = pos - pos.mean(axis=0)
    shape = (cage.import_info or {}).get("shape")
    if shape == "biconcave":
        pitch -= .75
    elif shape == "helix":
        yaw -= .15
        pitch += .18
    s, c = np.sin(yaw), np.cos(yaw)
    t, d = np.sin(pitch), np.cos(pitch)
    rotation = np.array([[c,0,s],[0,1,0],[-s,0,c]]) @ np.array([[1,0,0],[0,d,t],[0,-t,d]])
    if shape:
        rotation = np.diag([1., -1., -1.]) @ rotation
    elif cage.source == "remesh":
        # Open elongated fits side-on. The saved coordinates stay in the source frame.
        _, basis = principal_axes(cage.xyz)
        basis[2] = np.cross(basis[0], basis[1])
        if "target_cells" in cage.import_info:
            # Keep the source vertical on screen whenever the broad side permits.
            z_axis = basis[2]
            if z_axis[np.argmax(abs(z_axis))] < 0:
                z_axis = -z_axis
            up = [0, 0, 1] if abs(z_axis[1]) > .95 else [0, 1, 0]
            horizontal = np.cross(z_axis, up)
            horizontal /= np.linalg.norm(horizontal)
            basis = np.array([horizontal, np.cross(z_axis, horizontal), z_axis])
        rotation = basis.T @ rotation
    p = pos @ rotation
    extent = np.linalg.norm(pos, axis=1).max()
    if mode == "Target overlay":
        from remesh import overlay_points
        target = overlay_points(cage) @ rotation
        extent = max(extent, np.linalg.norm(target, axis=1).max())
    zoom = (.38 if poles else .435)*min(w, h)/extent
    xy = p[:, :2]*zoom + [w/2, h/2]
    pts = [tuple(row) for row in xy.round().astype(int)]
    radius = max(4, round((.20 if heat or mode in ("Equivalent faces", "Pentagons") else .31)*zoom))
    width = max(2, round(.17*zoom))
    hits = ImageDraw.Draw(hit_map) if hit_map is not None else None
    tints = None
    if mode == "Radial distance":
        radii = radial_distances(pos)
        values = ((radii-radii.min())/np.ptp(radii) if np.ptp(radii) > 1e-8
                  else np.full(len(radii), .5))
        tints = RADIAL(values, bytes=True)[:, :3]
    if heat:
        en = result["energy"]
        values = (en-en.min()) / max(float(np.ptp(en)), 1e-10)
        colors = {e:tuple(rgb[:3]) for e, rgb in zip(cage.edges, HEAT(values, bytes=True))}
    # Draw polygon panels back to front. Repaint the rim and vertices of
    # each panel to hide back-facing edges without needing a GPU.
    for index, face in sorted(enumerate(cage.faces), key=lambda pair: p[pair[1], 2].mean()):
        z = np.clip(p[face, 2].mean()/extent, 0, 1)
        polygon = [pts[i] for i in face]
        if hits is not None:
            hits.polygon(polygon, fill=index+1)
        if mode == "Equivalent faces":
            base = ([13, 135, 145] if index == selected else [255, 164, 52] if index in family
                    else [253, 227, 195] if len(face) == 5 else [240, 240, 243])
        elif mode == "Pentagons":
            base = [255, 142, 29] if len(face) == 5 else [243, 244, 246]
        elif tints is not None:
            base = 168 + .33*tints[face].mean(axis=0)
        elif heat or mode == "Symmetry axes":
            base = [246, 245, 248]
        else:
            base = {5: [255, 202, 128], 6: [255, 248, 231]}.get(len(face), [193, 224, 225])
        color = tuple(int(x*(.87+.13*z)) for x in base)
        draw.polygon(polygon, fill=color)
        for i, j in zip(face, face[1:]+face[:1]):
            col = colors[min(i,j), max(i,j)] if heat else (93, 92, 99)
            draw.line([pts[i], pts[j]], fill=col, width=width)
            if not heat:
                draw.line([pts[i], pts[j]], fill=(187, 184, 181), width=max(1, width*2//3))
        for i in face:
            ball = bead(radius, tuple(tints[i]) if tints is not None else None)
            x, y = pts[i]
            image.paste(ball, (x-radius, y-radius), ball)
    if mode == "Target overlay":
        for x, y, z in target*zoom + [w/2, h/2, 0]:
            if z >= 0:
                draw.ellipse([x-3, y-3, x+3, y+3], fill="#087e87", outline="white")
    if poles:
        # The two map cells fixed by each rotation locate the ideal axis.
        center = np.array([w/2, h/2])
        for a, b in poles:
            direction = p[list(a)].mean(axis=0) - p[list(b)].mean(axis=0)
            delta = direction[:2] * (.46*min(w, h)/max(np.linalg.norm(direction), 1e-12))
            ends = [tuple(center-delta), tuple(center+delta)]
            draw.line(ends, fill="white", width=3*scale)
            draw.line(ends, fill="#126182", width=scale)
            for x, y in ends:
                r = 3*scale
                draw.ellipse((x-r, y-r, x+r, y+r), fill="#126182", outline="white", width=scale)
    if axes:
        values, directions = principal_axes(pos-pos.mean(axis=0))
        origin = np.array([w/2, h/2])
        for i, color in enumerate(AXIS_COLORS):
            if not unique_axis(values, i):
                continue
            length = .42*min(w, h)*np.sqrt(values[i]/values[0])
            delta = length*(directions[i] @ rotation)[:2]
            ends = [tuple(origin-delta), tuple(origin+delta)]
            draw.line(ends, fill="white", width=5*scale)
            draw.line(ends, fill=color, width=3*scale)
            for x, y in ends:
                r = 5*scale
                draw.ellipse((x-r, y-r, x+r, y+r), fill=color, outline="white", width=scale)
    image = image.resize(size, Image.Resampling.LANCZOS)
    if tints is not None and np.ptp(radii) > 1e-8:
        ramp = Image.fromarray(RADIAL(np.linspace(0, 1, 150)[None, :], bytes=True)[:, :, :3])
        image.paste(ramp.resize((150, 5)), ((size[0]-150)//2, size[1]-6))
    return image


AXIS_COLORS = ("#00689a", "#8d287a", "#007052")


def unique_axis(values, i):
    return all(abs(values[i]-v) > 1e-5*values[0] for j, v in enumerate(values) if i != j)


def diffusion_label(fit):
    value = fit["D_sigma2_per_tau"]
    if value is None:
        reason = "try ≥ 20,000 steps" if fit["status"] == "too short" else fit["status"]
        return f"D (3D) unavailable  ·  {reason}"
    return f"D (3D) ≈ {value:.3g} σ²/τ  ·  {fit['status']}"


def chart(result, kind, size=(560, 280)):
    w, h = size
    fig = Figure(figsize=(w/100, h/100), dpi=100, facecolor="white")
    canvas = FigureCanvasAgg(fig)
    top = 36 if kind == "msd" else 15
    ax = fig.add_axes([58/w, 43/h, 1-78/w, 1-(43+top)/h])
    if kind == "msd":
        x, y = result["lag"], result["msd"]
        fit = result["summary"]["diffusion_3d"]
        fig.text(.5, 1-13/h, diffusion_label(fit), ha="center", va="center",
                 fontsize=9, weight="bold", color=ACCENT)
        ax.plot(x, y, lw=2, color="#e57707")
        ax.fill_between(x, y, alpha=.12, color="#ff9d00")
        if fit["D_sigma2_per_tau"] is not None:
            window = np.array([fit["start_tau"], fit["end_tau"]])
            ax.axvspan(*window, color=INK, alpha=.06)
            ax.plot(window, fit["slope"]*window + fit["intercept_sigma2"],
                    color=INK, lw=1.65, linestyle="--")
        ax.set(xlabel="Lag time (τ)", ylabel="MSD (σ²)", xlim=(0, x[-1]))
    else:
        vals = result["energy"]
        _, bins, bars = ax.hist(vals, bins=min(18, int(np.sqrt(len(vals)))+2), rwidth=.9)
        for patch, val in zip(bars, (bins[:-1]+bins[1:])/2):
            patch.set_facecolor(HEAT((val-vals.min())/max(float(np.ptp(vals)), 1e-10)))
        ax.set(xlabel="Mean energy (ε)", ylabel="Bonds")
        ax.yaxis.get_major_locator().set_params(integer=True)
    ax.set_ylim(bottom=0)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#e1e9ed")
    ax.tick_params(length=0, pad=4, labelsize=8, colors="#456077")
    for spine in ax.spines.values():
        spine.set_visible(False)
    for label in (ax.xaxis.label, ax.yaxis.label):
        label.set_color("#40576b")
        label.set_size(9)
    canvas.draw()
    return Image.fromarray(np.asarray(canvas.buffer_rgba()).copy()).convert("RGB")


def save_images(folder, cage, result=None):
    if result is None:
        particle(cage, size=(900, 820)).save(folder / "particle.png")
        if cage.source == "remesh":
            particle(cage, size=(900, 820), mode="Target overlay").save(folder / "target_overlay.png")
    else:
        particle(cage, result, size=(900, 820), heat=True).save(folder / "energy_map.png")
        for kind in ("msd", "histogram"):
            chart(result, kind, (760, 340)).save(folder / f"{kind}.png")
