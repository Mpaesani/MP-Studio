"""MP Studio desktop application and CLI."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess
import sys
import webbrowser
from threading import Event
import tkinter as tk
from tkinter import ttk, filedialog, messagebox, simpledialog

from PIL import Image, ImageTk

from cage import CATALOG, CENSUS, GROUPS, default_variant, representatives
from engine import export, simulate, executable, VERSION
from isomers import Library, candidate
from explorer import Filters
from external import explanation, face_counts, load_external, rescale
from remesh import remesh
import shapes
from render import shape_preview
from structure_io import ComponentRequired
from properties import principal_axes, properties, radial_distances, symmetry_features
from render import particle, chart, save_images, ACCENT, INK, AXIS_COLORS, VIEWS, unique_axis

ROOT = Path(__file__).resolve().parent
BG, MUTED, LINE, WHITE = "#f6f3ef", "#665f5b", "#e9dfd6", "#ffffff"


def label(parent, text, size=13, bold=False, color=INK, **kw):
    return tk.Label(parent, text=text, bg=parent["bg"], fg=color, bd=0,
                    font=("Segoe UI", -size, "bold" if bold else "normal"), **kw)


def button(parent, text, command, primary=False):
    return tk.Button(parent, text=text, command=command, bd=0, cursor="hand2",
                     fg=WHITE if primary else INK, bg=ACCENT if primary else "#ffead2",
                     activebackground="#8d3404" if primary else LINE,
                     activeforeground=WHITE if primary else INK,
                     font=("Segoe UI", -14, "bold"), padx=12, pady=8)


def mount(canvas, image):
    canvas.photo = ImageTk.PhotoImage(image)
    canvas.delete("all")
    canvas.create_image(canvas.winfo_width()/2, canvas.winfo_height()/2,
                        image=canvas.photo, anchor="center")


class PropertyPanel:
    metrics = [
        ("Rg_sigma", "Rg  (σ)"), ("mesh_sphericity", "Sphericity Ψ · mesh"),
        ("asphericity", "Asphericity"), ("acylindricity", "Acylindricity"),
        ("rms1_sigma", "Axis 1 · RMS  (σ)"), ("rms2_sigma", "Axis 2 · RMS  (σ)"),
        ("rms3_sigma", "Axis 3 · RMS  (σ)"), ("area_sigma2", "Mesh area  (σ²)"),
        ("volume_sigma3", "Mesh volume  (σ³)")]

    def __init__(self, parent, select):
        self.select = select
        self.rows = {}
        self.n = None
        self.frame = tk.Frame(parent, bg=WHITE, padx=14, pady=10)
        head = tk.Frame(self.frame, bg=WHITE)
        head.pack(fill="x")
        for i, caption in enumerate(("Ideal point group", "Pentagon pairs")):
            label(head, caption, 12, color=MUTED).grid(row=0, column=i, sticky="w")
            head.columnconfigure(i, weight=1)
        self.group = label(head, "", 15, True, ACCENT)
        self.group.grid(row=1, column=0, sticky="w")
        self.pairs = label(head, "", 15, True)
        self.pairs.grid(row=1, column=1, sticky="w")
        tk.Frame(self.frame, height=1, bg=LINE).pack(fill="x", pady=7)
        grid = tk.Frame(self.frame, bg=WHITE)
        grid.pack(fill="x", expand=True)
        self.cells = {}
        for i, title in enumerate(("Geometry", "Initial", "Run mean ± SD")):
            grid.columnconfigure(i, weight=1)
            label(grid, title, 12, True, MUTED).grid(row=0, column=i, sticky="e" if i else "w")
        for j, (key, caption) in enumerate(self.metrics, 1):
            color = AXIS_COLORS[j-5] if 5 <= j <= 7 else INK
            label(grid, caption, 13, color=color).grid(row=j, column=0, sticky="w", pady=1)
            self.cells[key] = label(grid, "", 13, True), label(grid, "—", 13)
            for i, cell in enumerate(self.cells[key], 1):
                cell.grid(row=j, column=i, sticky="e")
        tk.Frame(self.frame, height=1, bg=LINE).pack(fill="x", pady=7)
        header = tk.Frame(self.frame, bg=WHITE)
        header.pack(fill="x")
        self.caption = label(header, "", 15, True)
        self.caption.pack(side="left")
        self.rank = ttk.Combobox(header, state="readonly", width=16, font=("Segoe UI", -12),
                                 values=["Pairs first", "Highest Ψ", "Lowest asphericity"])
        self.rank.current(0)
        self.rank.pack(side="right")
        self.rank.bind("<<ComboboxSelected>>", self.rank_rows)
        self.hint = label(self.frame, "", 12, color=MUTED)
        self.hint.pack(anchor="w", pady=(3, 5))
        area = tk.Frame(self.frame, bg=WHITE)
        area.pack(fill="both", expand=True)
        style = ttk.Style()
        style.configure("MP.Treeview", font=("Segoe UI", -13), rowheight=22, foreground=INK)
        style.configure("MP.Treeview.Heading", font=("Segoe UI", -12, "bold"))
        style.map("MP.Treeview", background=[("selected", "#ffead2")],
                  foreground=[("selected", ACCENT)])
        columns = ("ID", "Group", "Pairs", "Ψ", "Asphericity")
        self.table = ttk.Treeview(area, show="headings", height=4, columns=columns,
                                  selectmode="browse", style="MP.Treeview")
        scroll = ttk.Scrollbar(area, orient="vertical", command=self.table.yview)
        self.table.configure(yscrollcommand=scroll.set)
        scroll.pack(side="right", fill="y")
        self.table.pack(side="left", fill="both", expand=True)
        for col, width in zip(columns, (32, 52, 45, 59, 85)):
            self.table.heading(col, text=col)
            self.table.column(col, width=width, anchor="center")
        self.table.bind("<<TreeviewSelect>>", self.pick)

    def pick(self, event):
        ids = self.table.selection()
        if ids and int(ids[0]) != self.variant:
            self.select(int(ids[0]))

    def update(self, cage, props, rows):
        self.variant = cage.variant
        order = props["group_order"]
        self.group.configure(text=f"{props['point_group']}  ·  {order} operation{'s' if order != 1 else ''}")
        ipr = "IPR met" if props["isolated_pentagon_rule"] else "IPR unmet"
        if not cage.classical:
            ipr = "IPR n/a"
        self.pairs.configure(text=f"{props['pentagon_pairs']}  ·  {ipr}")
        for key, (initial, run) in self.cells.items():
            digits = 2 if key in ("area_sigma2", "volume_sigma3") else 4
            initial.configure(text=f"{props['initial'][key]:.{digits}f}")
            value = "—"
            if "mean" in props:
                value = f"{props['mean'][key]:.{digits}f} ± {props['sd_time'][key]:.{digits}f}"
            run.configure(text=value)
        self.n = cage.n
        self.rows = rows
        self.caption.configure(text=f"{len(rows)} preview{'s' if len(rows) != 1 else ''}")
        self.rank_rows()

    def rank_rows(self, event=None):
        self.table.delete(*self.table.get_children())
        mode = self.rank.current()
        self.hint.configure(text=["Fewest pairs, then highest Ψ", "Highest mesh sphericity",
                                  "Lowest asphericity"][mode] + "  ·  Select a preview")
        if len(self.rows) == 1:
            self.hint.configure(text="Imported structure" if self.variant == 0 else
                                "One preview in the catalogue for this size")

        def score(i):
            props = self.rows[i]
            shape = props["initial"]
            return ((props["pentagon_pairs"], -shape["mesh_sphericity"]),
                    -shape["mesh_sphericity"], shape["asphericity"])[mode]

        self.ranking = sorted(self.rows, key=score)
        for j, i in enumerate(self.ranking, 1):
            p = self.rows[i]
            shape = p["initial"]
            values = [f"{i:02d}" if i else "File", p["point_group"], str(p["pentagon_pairs"]),
                      f"{shape['mesh_sphericity']:.4f}", f"{shape['asphericity']:.4f}"]
            self.table.insert("", "end", iid=str(i), values=values)
        self.table.selection_set(str(self.variant))
        self.table.focus(str(self.variant))
        self.table.see(str(self.variant))


class Finder:
    """On-demand tab for filtering previews and sampling more at a fixed N."""
    def __init__(self, parent, app):
        self.app = app
        self.frame = tk.Frame(parent, bg=WHITE, padx=12, pady=10)
        self.fields, self.values = {}, {}
        self.last_size = self.filters = None
        self.stop = Event()
        self.frame.bind("<Destroy>", lambda event: self.stop.set())
        header = tk.Frame(self.frame, bg=WHITE)
        header.pack(fill="x")
        label(header, "Initial geometry", 16, True).pack(side="left")
        self.clear = button(header, "Reset", self.reset)
        self.clear.configure(font=("Segoe UI", -12, "bold"), pady=2, padx=9)
        self.clear.pack(side="right")
        grid = tk.Frame(self.frame, bg=WHITE)
        grid.pack(fill="x", pady=(1, 8))
        for i, (name, title, options) in enumerate((
                ("nodes", "Nodes", ["All", *CATALOG]), ("group", "Group", ["Any", *GROUPS]),
                ("ipr", "IPR", ["Any", "Yes", "No"]), ("psi", "Min Ψ", None),
                ("asphericity", "Max asph.", None), ("pairs", "Exact pairs", None))):
            row, col = divmod(i, 3)
            grid.columnconfigure(col, weight=1, uniform="filters")
            pad = (0, 6 if col < 2 else 0)
            label(grid, title, 12, color=MUTED).grid(row=2*row, column=col, sticky="w", pady=(5, 1))
            var = tk.StringVar(value=options[0] if options else "")
            self.values[name] = var
            opts = dict(textvariable=var, width=6, font=("Segoe UI", -13))
            if options:
                field = ttk.Combobox(grid, state="normal" if name == "nodes" else "readonly",
                                     values=options, **opts)
            else:
                field = ttk.Entry(grid, **opts)
            field.grid(row=2*row+1, column=col, sticky="ew", padx=pad, ipady=1)
            self.fields[name] = field
        self.pending = None
        for var in self.values.values():
            var.trace_add("write", self.schedule)
        self.count = label(self.frame, "", 13, True, ACCENT)
        self.count.pack(anchor="w", pady=(3, 5))
        controls = tk.Frame(self.frame, bg=WHITE)
        controls.pack(side="bottom", fill="x", pady=(6, 0))
        self.search_btn = button(controls, "Explore new", self.start, True)
        self.search_btn.configure(font=("Segoe UI", -13, "bold"), pady=5)
        self.search_btn.pack(side="right")
        label(controls, "Check up to", 12, color=MUTED).pack(side="left")
        self.limit = ttk.Combobox(controls, width=4, values=[5, 10, 25, 50, 100],
                                  state="readonly", font=("Segoe UI", -13))
        self.limit.set(10)
        self.limit.pack(side="left", padx=5)
        self.note = label(self.frame, "", 12, color=MUTED, justify="left")
        self.note.pack(side="bottom", anchor="w", pady=(7, 0))
        area = tk.Frame(self.frame, bg=WHITE)
        area.pack(fill="both", expand=True)
        cols = ("MP", "ID", "Group", "Pairs", "Ψ", "Asph.")
        self.table = ttk.Treeview(area, show="headings", columns=cols, selectmode="browse",
                                  height=5, style="MP.Treeview")
        for col, width in zip(cols, (34, 32, 48, 40, 58, 60)):
            self.table.heading(col, text=col)
            self.table.column(col, width=width, minwidth=26, anchor="center")
        self.table.tag_configure("new", foreground=ACCENT, background="#fff4e6")
        scroll = ttk.Scrollbar(area, orient="vertical", command=self.table.yview)
        scroll.pack(side="right", fill="y")
        self.table.configure(yscrollcommand=scroll.set)
        self.table.pack(fill="both", expand=True)
        self.table.bind("<<TreeviewSelect>>", self.pick)

    def schedule(self, *_):
        if self.pending is not None:
            self.frame.after_cancel(self.pending)
        self.pending = self.frame.after(120, self.refresh)

    def activate(self):
        if self.last_size != self.app.cage.n:
            self.values["nodes"].set(self.app.cage.n)
        self.last_size = self.app.cage.n
        self.refresh()

    def reset(self):
        for key, value in zip(self.values, (self.app.cage.n, "Any", "Any", "", "", "")):
            self.values[key].set(value)
        self.refresh()

    def refresh(self):
        if self.pending is not None:
            self.frame.after_cancel(self.pending)
            self.pending = None
        if self.app.busy:
            return
        size = self.values["nodes"].get().strip()
        try:
            groups = CENSUS.get(int(size), GROUPS)
        except ValueError:
            groups = GROUPS
        choices = ["Any", *groups]
        self.fields["group"].configure(values=choices)
        if self.values["group"].get() not in choices:
            self.values["group"].set("Any")
        self.table.delete(*self.table.get_children())
        try:
            self.filters = Filters.parse(**{k: v.get() for k, v in self.values.items()})
        except ValueError as exc:
            self.filters = None
            self.count.configure(text=str(exc))
            self.note.configure(text="Leave a field empty to skip that filter.")
            self.search_btn.configure(state="disabled")
            return
        rows = self.filters.previews(self.app.library)
        for n, i, row in rows:
            self.insert(n, i, row)
        self.update_count()
        available = self.filters.available(self.app.library)
        self.search_btn.configure(state="normal" if available else "disabled")
        if self.filters.nodes is None:
            text = "Choose one size to explore new isomers."
        elif not available:
            text = "All isomers of this size and group are loaded."
        else:
            text = "Only matches are saved. No simulation runs."
        self.note.configure(text=text)

    def insert(self, n, i, row, new=False):
        shape = row["initial"]
        values = (n, f"{i:02d}", row["point_group"], row["pentagon_pairs"],
                  f"{shape['mesh_sphericity']:.4f}", f"{shape['asphericity']:.4f}")
        self.table.insert("", 0 if new else "end", iid=f"{n}-{i}", values=values,
                          tags=("new",) if new else ())

    def update_count(self):
        count = len(self.table.get_children())
        text = f"{count:,} matching preview{'s' if count != 1 else ''}   ·   Select a row"
        self.count.configure(text=text if count else "No matching previews")

    def pick(self, event=None):
        selection = self.table.selection()
        if not selection or self.app.busy:
            return
        n, i = map(int, selection[0].split("-"))
        self.last_size = n
        if (n, i) == (self.app.cage.n, self.app.cage.variant):
            return
        self.app.n.set(n)
        self.app.v.set(i)
        self.app.preview(keep_search=True)

    def enable_fields(self, enabled):
        for widget in [*self.fields.values(), self.limit, self.clear]:
            locked = isinstance(widget, ttk.Combobox) and widget is not self.fields["nodes"]
            state = "readonly" if locked else "normal"
            widget.configure(state=state if enabled else "disabled")

    def start(self):
        if self.app.busy:
            return
        self.refresh()
        if not self.filters or not self.filters.available(self.app.library):
            return
        self.stop.clear()
        self.checked = self.found = 0
        self.maximum = int(self.limit.get())
        self.stream = self.filters.explore(self.app.library, self.maximum, self.stop)
        self.enable_fields(False)
        self.app.set_busy(True)
        self.app.status.configure(text=f"Exploring MP{self.filters.nodes}   /   Checking initial geometry…", fg=ACCENT)
        self.search_btn.configure(text="Stop", command=self.cancel)
        self.advance()

    def cancel(self):
        self.stop.set()
        self.search_btn.configure(text="Stopping…", state="disabled")

    def advance(self):
        self.note.configure(text=f"{self.checked} / {self.maximum} checked   ·   {self.found} new matches")
        self.job = self.app.pool.submit(next, self.stream, "done")
        self.frame.after(40, self.poll)

    def poll(self):
        if not self.job.done():
            self.frame.after(40, self.poll)
            return
        try:
            item = self.job.result()
            if item != "done" and not self.stop.is_set():
                self.checked += 1
                if item:
                    cage, props = self.app.library.remember(*item, output=self.app.path)
                    self.insert(cage.n, cage.variant, props, new=True)
                    self.found += 1
                    self.update_count()
                    self.table.yview_moveto(0)
                if self.checked < self.maximum:
                    self.advance()
                    return
            self.finish("Stopped" if self.stop.is_set() else "Finished")
        except Exception as exc:
            self.finish("Interrupted")
            self.app.error(exc)

    def finish(self, reason):
        self.stream.close()
        self.app.set_busy(False)
        self.enable_fields(True)
        available = self.filters.available(self.app.library)
        self.search_btn.configure(text="Explore new", command=self.start,
                                  state="normal" if available else "disabled")
        self.note.configure(text=f"{reason}   ·   {self.checked} checked   ·   {self.found} new matches")
        self.app.status.configure(text=f"{reason}   /   {self.found} new matches saved   ·   "
                                      f"{self.checked} candidates checked.")
        if self.found:
            self.app.folder = self.app.path / "isomers"
            self.app.open_btn.configure(state="normal")
            rows = self.app.library.rows(self.app.cage.n)
            self.app.v.configure(values=list(rows))
            self.app.panel.rows = rows
            self.app.panel.caption.configure(text=f"{len(rows)} previews")
            self.app.panel.rank_rows()
        if self.table.selection():
            self.pick()


class TheoryPanel:
    """Short explanations and file-specific numbers share the export recipe."""
    def __init__(self, parent, change_scale):
        self.frame = tk.Frame(parent, bg=WHITE, padx=14, pady=10)
        head = tk.Frame(self.frame, bg=WHITE)
        head.pack(fill="x")
        self.heading = label(head, "Structure import", 16, True)
        self.heading.pack(side="left")
        self.scale = ttk.Combobox(head, state="readonly", width=12, font=("Segoe UI", -13),
                                  values=("MP scale", "Keep scale"))
        self.scale.pack(side="right")
        self.scale.bind("<<ComboboxSelected>>", change_scale)
        self.file = label(self.frame, "", 13, True, ACCENT, anchor="w", width=1)
        self.file.pack(fill="x", pady=(6, 2))
        self.selection = label(self.frame, "", 12, color=MUTED, anchor="w", justify="left")
        self.selection.pack(fill="x")
        grid = tk.Frame(self.frame, bg=WHITE)
        grid.pack(fill="x", pady=6)
        grid.columnconfigure(1, weight=1)
        self.buttons, self.metrics = {}, {}
        for i, key in enumerate(("Source", "Connectivity", "Topology", "Scale", "Shape fidelity",
                                 "Compatibility", "Shape retention")):
            label(grid, key, 13).grid(row=i, column=0, sticky="w")
            metric = label(grid, "", 12, True, anchor="e", width=1)
            metric.grid(row=i, column=1, sticky="ew", padx=4)
            self.metrics[key] = metric
            b = button(grid, "?", lambda k=key: self.explain(k))
            b.configure(padx=5, pady=0, font=("Segoe UI", -13, "bold"), width=1)
            b.grid(row=i, column=2, pady=2)
            self.buttons[key] = b
        box = tk.Frame(self.frame, bg=BG, padx=10, pady=8)
        box.pack(fill="both", expand=True)
        self.topic = label(box, "", 14, True, ACCENT)
        self.topic.pack(anchor="w", pady=(0, 4))
        self.reference = label(box, "", 12, True, ACCENT, cursor="hand2")
        self.reference.pack(side="bottom", anchor="w", pady=(5, 0))
        self.reference.bind("<Button-1>", lambda event: self.url and webbrowser.open(self.url))
        scroll = ttk.Scrollbar(box, orient="vertical")
        self.text = tk.Text(box, font=("Segoe UI", -13), bg=BG, fg=INK, width=1, height=3,
                            wrap="word", borderwidth=0, highlightthickness=0, spacing2=2,
                            yscrollcommand=scroll.set)
        scroll.configure(command=self.text.yview)
        scroll.pack(side="right", fill="y")
        self.text.pack(fill="both", expand=True)
        self.frame.bind("<Configure>", lambda e: self.selection.configure(wraplength=max(e.width-30, 180)))

    def update(self, cage, retention=None, topic=None):
        info = cage.import_info
        self.content = dict(explanation(cage if info else None, retention))
        self.fitted = cage.source == "remesh"
        self.pdb = bool(info and not self.fitted and info["filename"].lower().endswith(".pdb"))
        self.scale.configure(state="readonly" if info and not self.fitted else "disabled")
        self.scale.set(("Keep scale" if info["mode"] == "original" else "MP scale") if info else "Auto")
        self.file.configure(text=info["filename"] if info else "Import a closed MP cage")
        self.selection.configure(text=info["selection"] if info else "Import a cage or remesh a 3D shape.")
        values = {}
        if info:
            values = {"Source": info["units"], "Connectivity": info["method"],
                      "Topology": f"{cage.n} nodes · {len(cage.edges)} bonds",
                      "Scale": f"× {info['scale']:.6g}",
                      "Shape fidelity": f"RMSD {info['fidelity_rmsd_sigma']:.4f} σ",
                      "Compatibility": "Passed" if info["compatible"] else "Preview only",
                      "Shape retention": (f"RMSD/Rg₀ {retention['final_relative']:.2%}"
                                          if retention else "Run to measure")}
        if self.fitted:
            self.scale.set("Fitted scale")
            self.selection.configure(text=f"{info['sites']} sites · {info['selection']}")
            values.update(Source="Convex hull" if info["surface"] == "convex" else "Mesh surface",
                          Connectivity="Adaptive dual" if info["method"] == "adaptive" else "Classical 5/6",
                          Topology="5/6 cage" if cage.classical else "Extended cage")
            if "target_cells" in info:
                values.update(Source="Alpha shape" if info["surface"] == "alpha" else "Mesh faces",
                              Connectivity="Surface dual")
                values["Shape fidelity"] = f"Surface error {info['relative_error']:.2%}"
            else:
                values["Shape fidelity"] = f"Radial error {info['relative_error']:.2%}"
            if not topic and info["compatible"]:
                topic = "Shape fidelity"
        self.shape = info.get("shape") if info else None
        self.heading.configure(text="Shape Library" if self.shape else "Structure import")
        if self.shape:
            self.file.configure(text=shapes.title(self.shape)+"   /   MP"+str(cage.n))
            self.selection.configure(text=info["selection"])
            values["Source"] = "Parametric"
        for key, widget in self.metrics.items():
            value = values.get(key, "—")
            widget.configure(text=value, fg="#aa402e" if value == "Preview only" else INK)
        self.explain(topic or ("Connectivity" if not info or info["compatible"] else "Compatibility"))

    def explain(self, key):
        for name, b in self.buttons.items():
            b.configure(bg=ACCENT if key == name else "#ffead2", fg=WHITE if key == name else INK)
        self.topic.configure(text=key)
        if self.shape == "biconcave" and key == "Source":
            link, self.url = "Erythrocyte profile · Eq. 25", shapes.PROFILE_URL
        elif self.fitted and key in ("Source", "Connectivity", "Topology", "Scale", "Shape fidelity"):
            link, self.url = "How the fit works · offline", (ROOT / "docs" / "remeshing.html").as_uri()
        elif self.pdb and key in ("Source", "Connectivity"):
            link = "wwPDB · CONECT records"
            self.url = "https://www.wwpdb.org/documentation/file-format-content/format33/sect10.html"
        elif key in ("Connectivity", "Topology"):
            link, self.url = "Fullerene topology · Schwerdtfeger et al.", "https://doi.org/10.1002/wcms.1207"
        elif key in ("Shape retention", "Shape fidelity"):
            link, self.url = "Rigid alignment · Kabsch", "https://doi.org/10.1107/S0567739476001873"
        else:
            link, self.url = "MP model · Paesani & Ilie", "https://doi.org/10.1063/5.0232274"
        self.reference.configure(text=link+"  ↗" if link else "", cursor="hand2" if link else "")
        self.text.configure(state="normal")
        self.text.delete("1.0", "end")
        self.text.insert("1.0", self.content[key])
        self.text.configure(state="disabled")


class ShapeDialog:
    """Choose a target and adjust its proportions before creating the MP."""
    def __init__(self, app):
        self.app = app
        window = self.window = tk.Toplevel(app.root, bg=WHITE, padx=20, pady=16)
        window.title("Shape Library")
        window.transient(app.root)
        window.resizable(False, False)
        header = tk.Frame(window, bg=WHITE)
        header.pack(fill="x", pady=(0, 12))
        label(header, "Shape Library", 21, True).pack(side="left")
        self.nodes = ttk.Combobox(header, values=[60, 120, 180, 240], width=6, font=("Segoe UI", -14))
        self.nodes.pack(side="right")
        label(header, "Target nodes", 14, True).pack(side="right", padx=10)
        left = tk.Frame(window, bg=WHITE)
        left.pack(side="left", anchor="n")
        right = tk.Frame(window, bg=WHITE, width=336, height=430)
        right.pack(side="left", padx=(18, 0), anchor="n")
        right.pack_propagate(False)
        self.buttons = {}
        self.presets = {key: shapes.parameters(key) for key in shapes.SHAPES}
        for i, key in enumerate(shapes.SHAPES):
            icon = ImageTk.PhotoImage(shape_preview(key, self.presets[key], (122, 64)))
            border = tk.Frame(left, bg=LINE, padx=2, pady=2)
            border.grid(row=i//2, column=i%2, padx=3, pady=3, sticky="nsew")
            b = button(border, shapes.title(key), lambda name=key: self.select(name))
            b.configure(image=icon, compound="top", bg=WHITE, padx=5, pady=3,
                        highlightthickness=0, font=("Segoe UI", -13, "bold"))
            b.image = icon
            b.pack(fill="both", expand=True)
            self.buttons[key] = b
        self.heading = label(right, "", 17, True, ACCENT)
        self.heading.pack(anchor="w")
        self.preview = tk.Label(right, bg=WHITE, bd=0)
        self.preview.pack(fill="x", pady=4)
        self.note = label(right, "", 13, color=MUTED, justify="left", anchor="w", wraplength=324)
        self.note.pack(fill="x")
        footer = tk.Frame(right, bg=WHITE)
        footer.pack(side="bottom", fill="x", pady=(4, 6))
        button(footer, "Reset", self.reset).pack(side="left", padx=(0, 8))
        self.build = button(footer, "Build MP", self.submit, True)
        self.build.pack(side="right", expand=True, fill="x")
        self.fields = tk.Frame(right, bg=WHITE)
        self.fields.pack(fill="x", pady=5)
        current = app.cage.import_info or {}
        self.nodes.set(app.cage.n if "shape" in current else 180)
        if "shape" in current:
            self.presets[current["shape"]] = dict(current["parameters"])
        self.select(current.get("shape", "banana"))
        window.bind("<Return>", self.submit)
        window.bind("<Escape>", lambda event: window.destroy())
        window.update_idletasks()
        x = app.root.winfo_rootx()+(app.root.winfo_width()-window.winfo_width())//2
        y = app.root.winfo_rooty()+(app.root.winfo_height()-window.winfo_height())//2
        window.geometry(f"+{max(0, x)}+{max(0, y)}")
        window.grab_set()
        window.focus_set()

    def select(self, key):
        self.key = key
        for name, b in self.buttons.items():
            b.master.configure(bg=ACCENT if name == key else LINE)
            b.configure(fg=ACCENT if name == key else INK)
        self.heading.configure(text=shapes.title(key)+"   /   Target")
        self.note.configure(text=shapes.NOTES[key])
        for widget in self.fields.winfo_children():
            widget.destroy()
        self.sliders = {}
        for name, spec in shapes.SHAPES[key].items():
            row = tk.Frame(self.fields, bg=WHITE)
            row.pack(fill="x")
            label(row, spec.label, 13, True).pack(side="left")
            value = label(row, "", 13, True, ACCENT)
            value.pack(side="right")
            slider = tk.Scale(self.fields, from_=spec.minimum, to=spec.maximum,
                              resolution=spec.step, orient="horizontal", showvalue=False,
                              bg=WHITE, troughcolor="#ffead2", highlightthickness=0, bd=0,
                              activebackground=ACCENT, sliderlength=18, width=12)
            slider.set(self.presets[key][name])
            value.configure(text=f"{self.presets[key][name]:g}")
            slider.configure(command=lambda x, k=name, v=value: self.adjust(k, float(x), v))
            slider.pack(fill="x", pady=(2, 6))
            self.sliders[name] = slider
        self.draw()

    def adjust(self, name, x, label_widget):
        self.presets[self.key][name] = x
        label_widget.configure(text=f"{x:g}")
        self.draw()

    def draw(self):
        image = shape_preview(self.key, self.presets[self.key], (324, 144))
        self.preview.photo = ImageTk.PhotoImage(image)
        self.preview.configure(image=self.preview.photo)

    def reset(self):
        self.presets[self.key] = shapes.parameters(self.key)
        self.select(self.key)

    def submit(self, event=None):
        if self.nodes.get().strip() not in {str(n) for n in CATALOG}:
            messagebox.showerror("Target nodes", "Choose 20 or even N from 24 to 240.", parent=self.window)
            return
        n = int(self.nodes.get())
        values = dict(self.presets[self.key])
        self.window.destroy()
        self.app.fit_library(self.key, n, values)


class Studio:
    def __init__(self, root):
        self.root = root
        root.title(f"MP Studio v{VERSION}   /   MetaParticle")
        root.geometry("1180x730")
        root.minsize(1000, 660)
        root.configure(bg=BG)
        root.option_add("*TCombobox*Listbox.font", "{Segoe UI} 10")
        self.pool = ThreadPoolExecutor(max_workers=1)
        self.library = Library()
        self.catalogue_selection = None
        self.folder = self.cage = self.result = None
        self.busy = False
        self.yaw, self.pitch = .25, -.30
        self.heat = tk.BooleanVar(value=False)
        self.axes = tk.BooleanVar(value=False)
        self.features = self.selected_face = self.hit_map = self.press = None
        self.axis_index = 0
        self.group_buttons = {}
        self.path = ROOT / "runs"
        self.charts = {}
        self.resize = None
        root.bind("<Destroy>", self.close, add="+")
        self.inputs = []
        header = tk.Frame(root, bg=INK, padx=22, pady=13)
        header.pack(fill="x")
        label(header, "⬡", 25, True, "#ffac28").pack(side="left")
        label(header, f"  MP Studio v{VERSION}", 21, True, WHITE).pack(side="left")
        label(header, "   /   MetaParticle builder", 14, False, "#e7deda").pack(side="left")
        self.shapes_btn = button(header, "Shape Library…", self.open_library)
        self.shapes_btn.configure(pady=4)
        self.shapes_btn.pack(side="left", padx=22)
        self.inputs.append(self.shapes_btn)
        label(header, "●  LAMMPS detected" if executable() else "Export only  ·  LAMMPS not found",
              13, True, "#ffc373" if executable() else "#ffcf82").pack(side="right")
        footer = tk.Frame(root, bg=BG, padx=16, pady=10)
        footer.pack(side="bottom", fill="x")
        self.status = label(footer, "", 13, True, ACCENT, anchor="w")
        self.status.pack(side="left", fill="x", expand=True)
        self.open_btn = button(footer, "Open output folder", self.open_folder)
        self.open_btn.pack(side="right")
        self.open_btn.configure(state="disabled")
        body = tk.Frame(root, bg=BG)
        body.pack(fill="both", expand=True, padx=14, pady=(14, 0))
        body.columnconfigure(1, weight=6, minsize=330)
        body.columnconfigure(2, weight=5, minsize=350)
        body.rowconfigure(0, weight=1)
        sidebar = tk.Frame(body, bg=WHITE, padx=19, pady=8)
        sidebar.grid(row=0, column=0, sticky="nsew")
        label(sidebar, "Particle setup", 18, True).pack(anchor="w")
        self.n = self.control(sidebar, "Nodes", "52", sorted(CATALOG))
        self.v = self.control(sidebar, "Isomer", str(default_variant(52)), list(self.library.rows(52)))
        self.n.bind("<<ComboboxSelected>>", self.update_variants)
        self.n.bind("<Return>", self.update_variants)
        self.n.bind("<FocusOut>", self.update_variants)
        self.v.bind("<<ComboboxSelected>>", self.preview)
        self.v.bind("<Return>", self.preview)
        hint = tk.Frame(sidebar, bg=WHITE)
        hint.pack(fill="x", pady=4)
        self.size_hint = label(hint, "20 or even 24–240", 12, color=MUTED)
        self.size_hint.pack(side="left")
        load = label(hint, "Open isomer…", 12, True, ACCENT, cursor="hand2")
        load.pack(side="right")
        load.bind("<Button-1>", self.restore)
        self.action(sidebar, "Build preview", self.preview)
        self.build_btn = self.inputs[-1]
        imports = tk.Frame(sidebar, bg=WHITE)
        imports.pack(fill="x", pady=(5, 0))
        self.help_btn = button(imports, "?", self.show_theory)
        self.help_btn.configure(pady=3, padx=10, fg=ACCENT)
        self.help_btn.pack(side="right", padx=(5, 0))
        self.import_btn = button(imports, "Import…", self.open_structure)
        self.import_btn.configure(pady=3, padx=5)
        self.import_btn.pack(side="left", fill="x", expand=True)
        self.remesh_btn = button(imports, "Remesh…", self.open_remesh)
        self.remesh_btn.configure(pady=3, padx=5)
        self.remesh_btn.pack(side="left", fill="x", expand=True, padx=(5, 0))
        self.inputs.extend((self.import_btn, self.remesh_btn, self.help_btn))
        tk.Frame(sidebar, height=1, bg=LINE).pack(fill="x", pady=6)
        label(sidebar, "Quick run", 18, True).pack(anchor="w")
        self.steps = self.control(sidebar, "Steps", "20000", [5000, 20000, 50000, 100000])
        self.temp = self.control(sidebar, "Temperature", "1.0")
        self.seed = self.control(sidebar, "Seed", "198098")
        label(sidebar, "Langevin + NVE    ·    damp 2.37\nΔt 0.002 τ    ·    5,000 warm-up steps",
              12, color=MUTED, justify="left").pack(anchor="w", pady=(10, 4))
        self.action(sidebar, "Run & analyze", lambda: self.start(True), True)
        self.action(sidebar, "Export inputs", lambda: self.start(False))
        self.md_actions = self.inputs[-2:]
        dest = label(sidebar, "Change output location…", 12, True, ACCENT, cursor="hand2")
        dest.pack(pady=(3, 0))
        self.dest = dest
        dest.bind("<Button-1>", self.choose_path)

        main = tk.Frame(body, bg=WHITE, padx=14, pady=12)
        main.grid(row=0, column=1, sticky="nsew", padx=12)
        top = tk.Frame(main, bg=WHITE)
        top.pack(fill="x")
        self.title = label(top, "", 22, True)
        self.title.pack(side="left")
        self.mode = ttk.Combobox(top, state="readonly", width=16, values=VIEWS,
                                 font=("Segoe UI", -13))
        self.mode.current(0)
        self.mode.pack(side="right")
        self.mode.bind("<<ComboboxSelected>>", self.change_view)
        self.info = label(main, "", 13, color=MUTED)
        self.info.pack(anchor="w", pady=(5, 0))
        strip = tk.Frame(main, bg=WHITE)
        strip.pack(side="bottom", fill="x", pady=(6, 0))
        self.possible = label(strip, "", 12, True, ACCENT, justify="left")
        self.possible.pack(side="left")
        self.generate_btn = button(strip, "Generate another isomer", self.generate)
        self.generate_btn.configure(font=("Segoe UI", -12, "bold"), padx=7, pady=6,
                                    disabledforeground=MUTED)
        self.generate_btn.pack(side="right")
        self.groups = tk.Frame(main, bg=WHITE)
        self.groups.pack(side="bottom", fill="x", pady=(3, 0))
        self.group_caption = label(main, "", 13, True)
        self.group_caption.pack(side="bottom", anchor="w", pady=(5, 0))
        tk.Frame(main, height=1, bg=LINE).pack(side="bottom", fill="x", pady=(6, 0))
        self.legend = label(main, "", 13, color=INK)
        self.legend.pack(side="bottom")
        tools = tk.Frame(main, bg=WHITE)
        tools.pack(side="bottom", fill="x")
        self.hint = label(tools, "Drag to rotate  ·  Double-click to reset", 12, color=MUTED)
        self.hint.pack(side="left")
        self.axes_button = tk.Checkbutton(tools, text="Shape axes", bg=WHITE, activebackground=WHITE,
                                          fg=INK, font=("Segoe UI", -13), command=self.draw,
                                          variable=self.axes, cursor="hand2")
        self.axes_button.pack(side="right")
        self.view = tk.Canvas(main, bg=WHITE, width=1, height=1, highlightthickness=0, cursor="fleur")
        self.view.pack(fill="both", expand=True)
        self.view.bind("<ButtonPress-1>", self.begin_drag)
        self.view.bind("<ButtonRelease-1>", self.pick_feature)
        self.view.bind("<Double-Button-1>", self.reset)
        self.view.bind("<B1-Motion>", self.drag)
        self.view.bind("<Configure>", lambda event: self.draw())

        right = tk.Frame(body, bg=BG)
        right.grid(row=0, column=2, sticky="nsew")
        nav = tk.Frame(right, bg=WHITE)
        nav.pack(fill="x", pady=(0, 3))
        self.tabs = []
        for i, title in enumerate(("Particle Properties", "Run plots", "Find isomers")):
            tab = button(nav, title, lambda idx=i: self.switch(idx))
            tab.configure(font=("Segoe UI", -13, "bold"), padx=5)
            tab.pack(side="left", fill="x", expand=True)
            self.tabs.append(tab)
        pages = tk.Frame(right, bg=BG, width=1, height=1)
        pages.pack(fill="both", expand=True)
        self.panel = PropertyPanel(pages, self.select_isomer)
        plots = tk.Frame(pages, bg=BG)
        self.finder = Finder(pages, self)
        self.theory = TheoryPanel(pages, self.change_scale)
        self.pages = [self.panel.frame, plots, self.finder.frame, self.theory.frame]
        for page in self.pages:
            page.place(relwidth=1, relheight=1)
        for key, title, caption in [
                ("msd", "Center-of-mass MSD", "Unwrapped coordinates  ·  multiple time origins"),
                ("histogram", "Bond energy distribution", "One time average per bond  ·  FENE + WCA")]:
            panel = tk.Frame(plots, bg=WHITE, padx=12, pady=12)
            panel.pack(fill="both", expand=True, pady=(0, 12 if key == "msd" else 0))
            label(panel, title, 16, True).pack(anchor="w")
            subtitle = label(panel, caption, 12, color=MUTED)
            subtitle.pack(anchor="w", pady=(3, 4))
            if key == "msd":
                self.msd_caption = subtitle
                self.default_caption = caption
            canvas = tk.Canvas(panel, width=1, height=1, bg=WHITE, highlightthickness=0)
            canvas.pack(fill="both", expand=True)
            self.charts[key] = canvas
        root.bind("<Configure>", self.schedule)
        self.preview()

    def switch(self, idx):
        if idx == 2 and self.cage.import_info:
            idx = 3
        if idx == 2:
            self.finder.activate()
        self.pages[idx].tkraise()
        for i, tab in enumerate(self.tabs):
            active = i == idx or (i == 2 and idx == 3 and self.cage.import_info)
            tab.configure(bg=ACCENT if active else WHITE, fg=WHITE if active else MUTED)
        self.help_btn.configure(bg=ACCENT if idx == 3 else "#ffead2", fg=WHITE if idx == 3 else ACCENT)

    def select_isomer(self, variant):
        if self.busy:
            self.panel.table.selection_set(str(self.cage.variant))
            return
        if variant == self.cage.variant:
            return
        self.n.set(self.cage.n)
        self.v.set(variant)
        self.preview()

    def show_groups(self, n, current):
        if not self.groups.winfo_manager():
            self.groups.pack(side="bottom", fill="x", pady=(3, 0), before=self.group_caption)
        groups = representatives(n)
        count = len(groups)
        self.group_caption.configure(text=f"{count} point group{'s' if count != 1 else ''}   ·   Full census")
        self.current_group = current
        self.refresh_generation()
        for widget in self.group_buttons.values():
            widget.destroy()
        self.group_buttons.clear()
        columns = min(7, len(groups))
        for col in range(7):
            self.groups.columnconfigure(col, weight=int(col < columns), uniform="chips" if col < columns else "")
        for j, (name, variant) in enumerate(groups.items()):
            active = current == name
            chip = tk.Button(self.groups, text=name, command=lambda i=variant: self.select_isomer(i),
                             bg=ACCENT if active else BG, fg=WHITE if active else INK,
                             activebackground="#ffdab0", activeforeground=INK,
                             font=("Segoe UI", -13, "bold"), bd=0, padx=1, pady=1,
                             cursor="hand2")
            chip.grid(row=j//columns, column=j%columns, sticky="ew", padx=2, pady=2)
            self.group_buttons[name] = chip

    def control(self, parent, title, value, options=None):
        row = tk.Frame(parent, bg=WHITE)
        row.pack(fill="x", pady=(4, 0))
        label(row, title, 13).pack(side="left", padx=(0, 12))
        widget = ttk.Combobox(row, width=10, values=options, font=("Segoe UI", -14)) if options else ttk.Entry(
            row, width=12, font=("Segoe UI", -14))
        widget.insert(0, value)
        widget.pack(side="right", ipady=2)
        self.inputs.append(widget)
        return widget

    def action(self, parent, title, fn, primary=False):
        b = button(parent, title, fn, primary)
        b.configure(pady=5)
        b.pack(fill="x", pady=(6, 0))
        self.inputs.append(b)

    def update_variants(self, event=None):
        if self.busy or (self.cage and self.cage.import_info):
            return
        n = self.n.get().strip()
        if n.isdigit() and int(n) in CATALOG:
            self.v.configure(values=list(self.library.rows(int(n))))
            if self.cage is None or self.cage.n != int(n):
                self.v.set(default_variant(int(n)))
                self.preview()

    def preview(self, event=None, *, keep_search=False):
        if self.busy or (self.cage and self.cage.import_info):
            return False
        try:
            n, variant = int(self.n.get()), int(self.v.get())
            cage, props = self.library.get(n, variant)
        except ValueError as exc:
            self.status.configure(text=str(exc), fg="#aa402e")
            return False
        rows = self.library.rows(n)
        self.v.configure(values=list(rows))
        if self.cage is not cage:
            self.features = self.selected_face = None
            self.axis_index = 0
        self.cage, self.result = cage, None
        self.catalogue_selection = (n, variant)
        self.tabs[2].configure(text="Find isomers")
        self.size_hint.configure(text="20 or even 24–240")
        self.build_btn.configure(text="Build preview", command=self.preview)
        self.generate_btn.configure(command=self.generate)
        self.panel.update(cage, props, rows)
        self.show_groups(n, props["point_group"])
        if not keep_search:
            self.switch(0)
        self.msd_caption.configure(text=self.default_caption)
        self.heat.set(False)
        if self.mode.get() not in VIEWS:
            self.mode.set(VIEWS[0])
        self.mode.configure(values=VIEWS)
        self.title.configure(text=f"MP{n}   /   {variant:02d}")
        self.info.configure(text=f"{n} nodes    ·    {len(cage.edges)} bonds    ·    Initial geometry")
        self.status.configure(text="Ready   /   Build a model or start a short LAMMPS check.", fg=ACCENT)
        self.redraw()
        return True

    def refresh_generation(self):
        n, group = self.cage.n, self.current_group
        if self.cage.import_info:
            self.n.configure(state="disabled")
            self.v.configure(state="disabled")
            fitted = self.cage.source == "remesh"
            self.possible.configure(text=(f"Graph · {group}\n{len(self.cage.faces)} faces" if fitted
                                          else f"Imported · {group}\n{n//2-10} hexagons"))
            library = "shape" in self.cage.import_info
            self.generate_btn.configure(text="Edit shape…" if library else "?  Import details",
                                        command=self.open_library if library else self.show_theory,
                                        state="disabled" if self.busy else "normal")
            self.theory.scale.configure(state="disabled" if self.busy or fitted else "readonly")
            for b in self.md_actions:
                b.configure(state="normal" if not self.busy and self.cage.import_info["compatible"]
                            else "disabled")
            return
        count = CENSUS[n][group]
        loaded = len(self.library.loaded(n, group))
        self.possible.configure(text=f"Possible isomers · {group}\n{count:,}")
        caption = "Generate another isomer"
        if count == 1:
            caption = "Unique isomer"
        elif loaded >= count:
            caption = "All isomers loaded"
        self.generate_btn.configure(text=caption, state="disabled" if self.busy or loaded >= count else "normal")

    def set_busy(self, busy):
        self.busy = busy
        for widget in [*self.inputs, *self.group_buttons.values()]:
            widget.configure(state="disabled" if busy else "normal")
        for tab in self.tabs:
            tab.configure(state="disabled" if busy else "normal")
        self.refresh_generation()

    def generate(self):
        if self.busy or self.cage.import_info:
            return
        if (self.n.get().strip(), self.v.get().strip()) != (str(self.cage.n), str(self.cage.variant)):
            self.preview()
            return
        self.set_busy(True)
        self.generate_btn.configure(text="Generating…")
        self.status.configure(text=f"Building another MP{self.cage.n} in {self.current_group}…", fg=ACCENT)
        self.job = self.pool.submit(self.library.another, self.cage.n, self.current_group, self.path)
        self.root.after(50, self.finish_generation)

    def finish_generation(self):
        if not self.job.done():
            self.root.after(50, self.finish_generation)
            return
        self.set_busy(False)
        try:
            cage, _ = self.job.result()
        except Exception as exc:
            self.error(exc)
            return
        self.select_isomer(cage.variant)
        self.folder = self.path / "isomers"
        self.open_btn.configure(state="normal")
        self.status.configure(text=f"MP{cage.n} · {self.current_group} · {cage.variant:02d} saved in isomers   /   "
                                   "Ready to export or run.")

    def show_theory(self):
        if self.busy:
            return
        if not self.cage.import_info:
            self.theory.update(self.cage)
        self.switch(3)

    def open_library(self):
        if not self.busy:
            self.shape_dialog = ShapeDialog(self)

    def fit_library(self, key, n, values):
        if self.busy:
            return
        self.set_busy(True)
        self.status.configure(text=f"Fitting {shapes.title(key)}   /   Checking MP{n} geometry…", fg=ACCENT)
        self.job = self.pool.submit(shapes.build_shape, key, n, values)
        self.root.after(50, self.finish_import)

    def open_structure(self):
        if self.busy:
            return
        path = filedialog.askopenfilename(title="Import a closed MP structure",
                                          filetypes=[("MP structures", "*.pdb *.xyz *.data *.lmp *.lammps *.obj *.wrl *.vrml"),
                                                     ("All files", "*.*")])
        if path:
            self.import_structure(path)

    def open_remesh(self):
        if self.busy:
            return
        path = filedialog.askopenfilename(title="Choose a 3D shape to remesh",
                                         filetypes=[("Shapes", "*.pdb *.xyz *.data *.lmp *.lammps *.obj *.wrl *.vrml"),
                                                    ("All files", "*.*")])
        if not path:
            return
        dialog = tk.Toplevel(self.root, bg=WHITE, padx=20, pady=16)
        dialog.title("Remesh shape")
        dialog.transient(self.root)
        dialog.resizable(False, False)
        label(dialog, "Fit a new MP shell", 18, True).pack(anchor="w")
        label(dialog, Path(path).name, 13, True, ACCENT, wraplength=355).pack(anchor="w", pady=(3, 10))
        fields = tk.Frame(dialog, bg=WHITE)
        fields.pack(fill="x")
        fields.columnconfigure(1, weight=1)

        def field(row, caption, options, value):
            label(fields, caption, 14).grid(row=row, column=0, sticky="w", padx=(0, 20), pady=5)
            widget = ttk.Combobox(fields, values=options, state="readonly" if options else "normal",
                                  font=("Segoe UI", -14))
            widget.set(value)
            widget.grid(row=row, column=1, sticky="ew")
            return widget

        nodes = field(0, "Target nodes", (), "180")
        method = field(1, "Network", ("Adaptive", "Classical 5/6"), "Adaptive")
        surface = field(2, "Surface", ("Auto", "Convex hull", "Mesh faces", "Alpha shape"), "Auto")
        chain = None
        if Path(path).suffix.lower() == ".pdb":
            chain = field(3, "Chain (blank = all)", (), "")
        label(dialog, "Choose 20 or even N from 24 to 240. Adaptive allows other ring sizes. "
              "Classical keeps pentagons and hexagons. Both replace the original bonds.",
              13, wraplength=354, justify="left").pack(anchor="w", pady=(12, 6))
        label(dialog, "Auto follows mesh faces or uses a convex hull for points. "
              "Use Adaptive for deep bends. For concave point clouds, try Alpha shape. "
              "PDB uses heavy ATOM sites first.",
              13, color=MUTED, wraplength=354, justify="left").pack(anchor="w")

        def fit(event=None):
            if nodes.get().strip() not in {str(n) for n in CATALOG}:
                messagebox.showerror("Target nodes", "Choose 20 or even N from 24 to 240.", parent=dialog)
                return
            args = (int(nodes.get()), ("adaptive", "classical")[method.current()],
                    ("auto", "convex", "mesh", "alpha")[surface.current()],
                    (chain.get().strip() or None) if chain else None)
            dialog.destroy()
            self.fit_shape(path, *args)

        button(dialog, "Preview shape", fit, True).pack(fill="x", pady=(15, 0))
        dialog.bind("<Return>", fit)
        dialog.bind("<Escape>", lambda e: dialog.destroy())
        dialog.geometry(f"+{self.root.winfo_rootx()+90}+{self.root.winfo_rooty()+80}")
        dialog.grab_set()
        nodes.focus_set()
        nodes.selection_range(0, "end")

    def fit_shape(self, path, n=180, method="adaptive", surface="auto", chain=None):
        if self.busy:
            return
        self.set_busy(True)
        self.status.configure(text="Remeshing   /   Fitting the surface and checking distances…", fg=ACCENT)
        self.job = self.pool.submit(remesh, path, n, method, surface, chain)
        self.root.after(50, self.finish_import)

    def import_structure(self, path, component=None):
        if self.busy:
            return
        self.set_busy(True)
        self.status.configure(text="Reading structure   /   Checking bonds, faces and distances…", fg=ACCENT)
        self.import_path = path
        self.job = self.pool.submit(load_external, path, component=component)
        self.root.after(50, self.finish_import)

    def finish_import(self):
        if not self.job.done():
            self.root.after(50, self.finish_import)
            return
        self.set_busy(False)
        try:
            cage, props = self.job.result()
        except ComponentRequired as exc:
            self.status.configure(text="Choose a PDB residue to import.")
            name = simpledialog.askstring("PDB selection", "Enter a residue ID from this file\n"
                                          + ", ".join(exc.names[:12]), initialvalue=exc.names[0],
                                          parent=self.root)
            if name and name.strip():
                self.import_structure(self.import_path, name.strip())
            else:
                self.status.configure(text="Import cancelled.")
            return
        except Exception as exc:
            self.error(exc)
            return
        self.show_external(cage, props)

    def show_external(self, cage, props, topic=None):
        self.cage, self.result = cage, None
        self.features = self.selected_face = None
        self.axis_index = 0
        self.current_group = props["point_group"]
        self.n.set(cage.n)
        library = "shape" in cage.import_info
        self.v.set("Shape" if library else "File")
        fitted = cage.source == "remesh"
        self.size_hint.configure(text="Remeshed shape" if fitted else "External cage")
        self.build_btn.configure(text="Back to catalogue", command=self.back_to_catalogue)
        self.tabs[2].configure(text="Shape details" if library else "Import details")
        self.panel.update(cage, props, {0: props})
        self.theory.update(cage, topic=topic)
        self.msd_caption.configure(text=self.default_caption)
        self.heat.set(False)
        if self.mode.get() not in VIEWS:
            self.mode.set(VIEWS[0])
        self.mode.configure(values=(*VIEWS, "Target overlay") if fitted else VIEWS)
        for widget in self.group_buttons.values():
            widget.destroy()
        self.group_buttons.clear()
        self.groups.pack_forget()
        d = cage.import_info["initial"]
        self.group_caption.configure(text=f"Bonds   {d['min_bond']:.3f} – {d['max_bond']:.3f} σ"
                                          f"   ·   Mean {d['mean_bond']:.3f} σ")
        self.refresh_generation()
        self.switch(3)
        self.title.configure(text=f"MP{cage.n}   /   " + ("Fit" if fitted else "File"))
        if library:
            self.yaw, self.pitch = .25, -.30
            self.size_hint.configure(text="Shape Library")
        self.info.configure(text=f"{cage.n} nodes    ·    {len(cage.edges)} bonds    ·    Initial geometry")
        ok = cage.import_info["compatible"]
        self.status.configure(text="Import checked   /   Select ? for formulas and file details." if ok else
                              "Preview only   /   Check compatibility and scale before export.",
                              fg=ACCENT if ok else "#aa402e")
        if library:
            self.status.configure(text="Shape ready   /   Check Target overlay or edit the shape." if ok else
                                  "Preview only   /   Try more nodes or reduce the shape complexity.")
        self.redraw()

    def change_scale(self, event=None):
        if self.busy or not self.cage.import_info or self.cage.source == "remesh":
            return
        mode = ("mp", "original")[self.theory.scale.current()]
        if mode != self.cage.import_info["mode"]:
            cage = rescale(self.cage, mode)
            self.show_external(cage, properties(cage), "Scale" if cage.import_info["compatible"]
                               else "Compatibility")

    def back_to_catalogue(self, selection=None):
        if self.busy:
            return
        n, variant = selection or self.catalogue_selection
        self.n.set(n)
        self.v.set(variant)
        self.cage = None
        for widget in self.inputs:
            widget.configure(state="normal")
        self.preview()

    def restore(self, event=None):
        if self.busy:
            return
        folder = self.path / "isomers"
        path = filedialog.askopenfilename(title="Open an isomer or model.json",
                                          initialdir=folder if folder.is_dir() else self.path,
                                          filetypes=[("MP Studio JSON", "*.json")])
        if path:
            try:
                cage, props = self.library.restore(path)
            except (ValueError, OSError) as exc:
                self.error(exc)
                return
            if cage.import_info:
                self.show_external(cage, props)
            else:
                self.back_to_catalogue((cage.n, cage.variant))

    def start(self, run):
        if self.busy or (not self.cage.import_info and not self.preview()):
            return
        try:
            self.folder = export(self.cage, self.path, int(self.steps.get()),
                                 float(self.temp.get()), int(self.seed.get()))
            self.open_btn.configure(state="normal")
            save_images(self.folder, self.cage)
        except (ValueError, OSError) as exc:
            self.error(exc)
            return
        if not run:
            self.status.configure(text=f"Inputs exported   /   {self.folder.name}")
            return
        self.set_busy(True)
        self.status.configure(text="Running LAMMPS   /   Minimization, warm-up and sampling…")
        self.job = self.pool.submit(simulate, self.folder)
        self.root.after(100, self.finish)

    def finish(self):
        if not self.job.done():
            self.root.after(100, self.finish)
            return
        self.set_busy(False)
        try:
            self.result = self.job.result()
            save_images(self.folder, self.cage, self.result)
        except Exception as exc:
            self.error(exc)
            return
        summary = self.result["summary"]
        props = summary["particle_properties"]
        if self.cage.import_info:
            self.theory.update(self.cage, summary["shape_retention"], "Shape retention")
            self.panel.update(self.cage, props, {0: props})
        else:
            self.panel.update(self.cage, props, self.library.rows(self.cage.n))
        self.run_caption = (f"{self.cage.n} nodes   ·   {len(self.cage.edges)} bonds   ·   Last frame\n"
                                 f"Mean Rg {summary['mean_rg']:.3f} σ   ·   Max bond {summary['max_bond']:.3f} σ\n"
                                 f"Mean bond energy {summary['mean_bond_energy']:.3f} ε")
        self.info.configure(text=self.run_caption, justify="left")
        self.switch(1)
        extras = ("Target overlay",) if self.cage.source == "remesh" else ()
        self.mode.configure(values=(*VIEWS, *extras, "Bond energy"))
        self.mode.set("Bond energy")
        self.heat.set(True)
        fit = summary["diffusion_3d"]
        if fit["D_sigma2_per_tau"] is not None:
            self.msd_caption.configure(text=(
                f"Dashed fit   {fit['start_tau']:.1f}–{fit['end_tau']:.1f} τ    ·    R² {fit['r2']:.3f}"))
        self.status.configure(text=f"{summary['status'].capitalize()}   /   {summary['frames']} frames   ·   {self.folder.name}",
                              fg="#a85214" if summary["warnings"] else ACCENT)
        self.redraw()
        if summary["warnings"]:
            messagebox.showwarning("Check the run log", "\n".join(summary["warnings"][:5]))

    def error(self, exc):
        self.status.configure(text="Check failed   /   " + str(exc)[:70], fg="#aa402e")
        messagebox.showerror("MP Studio", str(exc))

    def close(self, event):
        if event.widget is self.root:
            if self.resize:
                self.root.after_cancel(self.resize)
            self.pool.shutdown(wait=False)

    def schedule(self, event):
        if event.widget is self.root:
            if self.resize:
                self.root.after_cancel(self.resize)
            self.resize = self.root.after(120, self.redraw)

    def redraw(self):
        self.draw()
        for key, canvas in self.charts.items():
            w, h = canvas.winfo_width(), canvas.winfo_height()
            canvas.delete("all")
            if self.result is not None and w > 220 and h > 90:
                mount(canvas, chart(self.result, key, (w, h)))
            else:
                for i in range(5):
                    y = 18+(h-36)*i/4
                    canvas.create_line(16, y, w-16, y, fill=BG)
                canvas.create_text(w/2, h/2, text="Available after a quick run",
                                   fill=MUTED, font=("Segoe UI", -13))

    def change_view(self, event=None):
        self.heat.set(self.mode.get() == "Bond energy")
        if self.result is not None and self.cage.source == "remesh":
            self.info.configure(text=("Initial fit and target surface\nBefore minimization and sampling\n"
                                     "Front-facing target samples in teal" if self.mode.get() == "Target overlay"
                                     else self.run_caption))
        self.draw()

    def draw(self):
        w, h = self.view.winfo_width(), self.view.winfo_height()
        if not self.cage or min(w, h) < 20:
            return
        mode = self.mode.get()
        energy = mode == "Bond energy" and self.result is not None
        result = None if mode == "Target overlay" else self.result
        pos = self.cage.xyz if result is None else result["xyz"]
        family, poles = (), ()
        selected = self.selected_face
        self.hit_map = None
        hint = "Drag to rotate  ·  Double-click to reset"
        rotational = mode == "Symmetry axes"
        self.axes_button.configure(state="disabled" if rotational else "normal")
        if (rotational or mode == "Equivalent faces") and self.features is None:
            self.features = symmetry_features(self.cage)
        if energy:
            en = self.result["energy"]
            text = f"Violet   {en.min():.2f} ε     →     Gold   {en.max():.2f} ε"
        elif mode == "Target overlay":
            text = f"Teal target  ·  Initial fit  ·  Error {self.cage.import_info['relative_error']:.2%}"
        elif mode == "Radial distance":
            r = radial_distances(pos)
            cv = 100*r.std()/r.mean()
            text = (f"Uniform radius   ·   {r.mean():.3f} σ" if r.max()-r.min() <= 1e-8 else
                    f"{r.min():.3f} σ   ·   Radial CV {cv:.2f}%   ·   {r.max():.3f} σ")
        elif mode == "Equivalent faces":
            # MP540 has 272 faces. An 8-bit image aliases IDs above 255.
            self.hit_map = Image.new("I", (2*w, 2*h))
            hint = "Click a face  ·  Drag to rotate"
            families = self.features[0]
            if selected is None:
                text = f"{len(set(families))} face families   ·   {self.current_group} symmetry"
            else:
                family = families[selected]
                k = len(self.cage.faces[selected])
                kind = {5: "pentagon", 6: "hexagon"}.get(k, f"{k}-gon")
                total = sum(len(f) == k for f in self.cage.faces)
                text = f"Face {selected+1}   ·   {len(family)} of {total} {kind}s in family"
                hint = "Teal selection  ·  Orange equivalents"
        elif rotational:
            axes = self.features[1]
            if axes:
                orders = sorted(axes, reverse=True)
                order = orders[self.axis_index % len(orders)]
                poles = axes[order]
                hint = "Click for next order  ·  Drag to rotate" if len(orders) > 1 else "Drag to rotate"
                text = f"Ideal {self.current_group}   ·   {len(poles)} × {order}-fold rotation"
            else:
                text = f"{self.current_group} has no nontrivial rotation axis"
        elif mode == "Pentagons":
            count = sum(len(f) == 5 for f in self.cage.faces)
            text = f"{count} pentagons   ·   {self.cage.contacts} shared edges"
        elif not self.cage.classical:
            text = face_counts(self.cage)
        else:
            text = f"12 pentagons (apricot)     ·     {self.cage.n//2-10} hexagons (ivory)"
        self.hint.configure(text=hint)
        show_axes = self.axes.get() and not rotational
        mount(self.view, particle(self.cage, result, self.yaw, self.pitch, (w, h),
                                  energy, show_axes, mode=mode, family=family,
                                  selected=selected, poles=poles, hit_map=self.hit_map))
        if show_axes:
            values, _ = principal_axes(pos-pos.mean(axis=0))
            count = sum(unique_axis(values, i) for i in range(3))
            note = {0: "Equivalent axes · no unique direction", 1: "Only the unique axis is shown",
                    3: "Principal axes · 1 blue   2 purple   3 green"}[count]
            text += "\n" + note
        self.legend.configure(text=text)

    def begin_drag(self, event):
        self.origin = event.x, event.y
        self.press = self.origin

    def pick_feature(self, event):
        if self.press is None or max(abs(event.x-self.press[0]), abs(event.y-self.press[1])) > 3:
            return
        if self.hit_map is not None:
            x, y = 2*event.x, 2*event.y
            hit = (self.hit_map.getpixel((x, y)) if 0 <= x < self.hit_map.width
                   and 0 <= y < self.hit_map.height else 0)
            self.selected_face = hit-1 if hit and hit-1 != self.selected_face else None
        elif self.mode.get() == "Symmetry axes":
            self.axis_index += 1
        else:
            return
        self.draw()

    def drag(self, event):
        x, y = self.origin
        if self.press is not None:
            if max(abs(event.x-x), abs(event.y-y)) <= 3:
                return
            self.press = None
        self.yaw += (event.x-x)*.012
        self.pitch += (event.y-y)*.012
        self.begin_drag(event)
        self.draw()

    def reset(self, event):
        self.begin_drag(event)
        self.press = self.selected_face = None
        self.axis_index = 0
        self.yaw, self.pitch = .25, -.30
        self.draw()

    def choose_path(self, event):
        if not self.busy:
            path = filedialog.askdirectory(title="Save future runs to", initialdir=self.path.parent)
            if path:
                self.path = Path(path)
                self.status.configure(text=f"New runs will be saved in {path}")

    def open_folder(self):
        if sys.platform == "win32":
            os.startfile(str(self.folder))
        else:
            subprocess.Popen(["open" if sys.platform == "darwin" else "xdg-open", str(self.folder)])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nodes", type=int, help="Build this size without opening the GUI")
    parser.add_argument("--isomer", type=int, help="Local catalogue ID")
    parser.add_argument("--list-groups", action="store_true", help="List groups and exact isomer counts")
    parser.add_argument("--group", help="Select a point group, e.g. Ih or D3h")
    parser.add_argument("--generate", action="store_true", help="Generate another isomer in --group")
    parser.add_argument("--generation-seed", type=int, help="Optional search seed, independent of MD")
    parser.add_argument("--from-model", type=Path, help="Rebuild a saved isomer or model.json")
    parser.add_argument("--import-structure", type=Path, help="Import a PDB, XYZ, LAMMPS, OBJ or WRL cage")
    parser.add_argument("--shape", choices=list(shapes.SHAPES), help="Fit a library target (default 180 nodes)")
    parser.add_argument("--param", action="append", default=[], metavar="NAME=VALUE",
                        help="Set a library shape parameter. Repeat for more.")
    parser.add_argument("--remesh", type=Path, help="Fit a new shell to a shape (default 180 nodes)")
    parser.add_argument("--network", choices=["adaptive", "classical"], help="Remesh topology")
    parser.add_argument("--surface", choices=["auto", "convex", "mesh", "alpha"], help="Remesh target")
    parser.add_argument("--chain", help="PDB chain for remeshing (default all)")
    parser.add_argument("--component", help="PDB HET residue, e.g. 60C:A:101")
    parser.add_argument("--scale", choices=["auto", "original", "mp"], help="External coordinate scale")
    parser.add_argument("--steps", type=int, default=20000)
    parser.add_argument("--temp", type=float, default=1.0)
    parser.add_argument("--seed", type=int, default=198098)
    parser.add_argument("--output", type=Path, default=ROOT / "runs")
    parser.add_argument("--run", action="store_true", help="Run LAMMPS after CLI export")
    args = parser.parse_args()
    if args.generation_seed is not None and not args.generate:
        parser.error("--generation-seed needs --generate")
    if (args.scale or args.component) and not args.import_structure:
        parser.error("--component and --scale require --import-structure")
    if (args.network or args.surface or args.chain) and not args.remesh:
        parser.error("--network, --surface and --chain require --remesh")
    if args.param and not args.shape:
        parser.error("--param requires --shape")
    if args.shape:
        if any((args.import_structure, args.remesh, args.from_model, args.isomer is not None,
                args.group, args.generate, args.list_groups)):
            parser.error("--shape supplies the geometry and network")
        try:
            params = {}
            for entry in args.param:
                name, sep, value = entry.partition("=")
                if not sep or name in params:
                    parser.error("Use --param NAME=VALUE once per parameter.")
                params[name] = float(value)
            cage, _ = shapes.build_shape(args.shape, args.nodes if args.nodes is not None else 180, params)
            d = cage.import_info
            print(f"{shapes.title(args.shape)}  {d['selection']}  Surface error {d['relative_error']:.2%}")
            if not d["compatible"]:
                parser.error("Preview only. Try more nodes or reduce the shape complexity.")
        except ValueError as exc:
            parser.error(str(exc))
    elif args.remesh:
        if any((args.import_structure, args.from_model, args.isomer is not None, args.group,
                args.generate, args.list_groups)):
            parser.error("--remesh builds its own topology")
        try:
            cage, _ = remesh(args.remesh, 180 if args.nodes is None else args.nodes,
                             args.network or "adaptive", args.surface or "auto", args.chain)
            d = cage.import_info
            print(f"{d['sites']} sites · {d['surface']} · {d['method']} · {face_counts(cage)}")
            metric = "surface" if "target_cells" in d else "radial"
            print(f"Relative {metric} error {d['relative_error']:.2%}")
            if not d["compatible"]:
                parser.error("Preview only. Try another resolution or network.")
        except (ValueError, OSError) as exc:
            parser.error(str(exc))
    elif args.import_structure:
        if any((args.from_model, args.nodes is not None, args.isomer is not None, args.group,
                args.generate, args.list_groups)):
            parser.error("--import-structure supplies the size and topology")
        try:
            cage, _ = load_external(args.import_structure, args.scale or "auto", args.component)
            if not cage.import_info["compatible"]:
                parser.error("Incompatible starting distances. Inspect the preview in Studio.")
        except (ValueError, OSError) as exc:
            parser.error(str(exc))
    elif args.from_model:
        if any((args.nodes is not None, args.isomer is not None, args.group, args.generate, args.list_groups)):
            parser.error("--from-model supplies the size and topology")
        try:
            cage, _ = Library().restore(args.from_model)
        except (ValueError, OSError) as exc:
            parser.error(str(exc))
    elif args.nodes is None:
        if len(sys.argv) > 1:
            parser.error("--nodes is required for command-line mode")
        root = tk.Tk()
        Studio(root)
        root.mainloop()
        return
    else:
        if args.nodes not in CATALOG:
            parser.error("Choose 20 or even N from 24 to 240")
        groups = representatives(args.nodes)
        if args.generate and (not args.group or args.list_groups):
            parser.error("Use --generate with --group and without --list-groups")
        if args.list_groups:
            counts = CENSUS[args.nodes]
            print(f"Full point-group census   MP{args.nodes}   {len(groups)} groups   {sum(counts.values()):,} isomers")
            for name, variant in groups.items():
                print(f"{name:4}  {counts[name]:>14,}   --isomer {variant}")
            return
        if args.group and (args.group not in groups or args.isomer is not None):
            parser.error("Choose one group without --isomer. Available groups: " + ", ".join(groups))
        variant = groups[args.group] if args.group else args.isomer
        if variant is None:
            variant = default_variant(args.nodes)
        try:
            if args.generate:
                cage, _ = Library().another(args.nodes, args.group, seed=args.generation_seed)
            else:
                cage, _ = candidate(args.nodes, variant)
        except ValueError as exc:
            parser.error(str(exc))
    folder = export(cage, args.output, args.steps, args.temp, args.seed)
    print(folder, flush=True)
    save_images(folder, cage)
    if args.run:
        result = simulate(folder)
        save_images(folder, cage, result)
        print(result["summary"])


if __name__ == "__main__":
    main()
