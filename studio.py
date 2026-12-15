"""MP Studio desktop application and CLI."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess
import sys
import tkinter as tk
from tkinter import ttk, filedialog, messagebox

from PIL import ImageTk

from cage import CATALOG, build
from engine import export, simulate, executable, VERSION
from render import particle, chart, save_images, ACCENT, INK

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


class Studio:
    def __init__(self, root):
        self.root = root
        root.title(f"MP Studio v{VERSION}   /   MetaParticle")
        root.geometry("1180x730")
        root.minsize(1000, 660)
        root.configure(bg=BG)
        root.option_add("*TCombobox*Listbox.font", "{Segoe UI} 10")
        self.pool = ThreadPoolExecutor(max_workers=1)
        self.folder = self.cage = self.result = None
        self.busy = False
        self.yaw, self.pitch = .25, -.30
        self.heat = tk.BooleanVar(value=False)
        self.path = ROOT / "runs"
        self.charts = {}
        self.resize = None
        self.inputs = []
        header = tk.Frame(root, bg=INK, padx=22, pady=13)
        header.pack(fill="x")
        label(header, "⬡", 25, True, "#ffac28").pack(side="left")
        label(header, f"  MP Studio v{VERSION}", 21, True, WHITE).pack(side="left")
        label(header, "   /   MetaParticle builder", 14, False, "#e7deda").pack(side="left")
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
        sidebar = tk.Frame(body, bg=WHITE, padx=19, pady=17)
        sidebar.grid(row=0, column=0, sticky="nsew")
        label(sidebar, "Particle setup", 18, True).pack(anchor="w")
        self.n = self.control(sidebar, "Nodes", "52", sorted(CATALOG))
        self.v = self.control(sidebar, "Isomer", "1", [1, 2, 3, 4])
        self.n.bind("<<ComboboxSelected>>", self.update_variants)
        self.n.bind("<Return>", self.update_variants)
        self.n.bind("<FocusOut>", self.update_variants)
        self.v.bind("<<ComboboxSelected>>", self.preview)
        self.v.bind("<Return>", self.preview)
        label(sidebar, "20 or even 24–240", 12, color=MUTED).pack(anchor="w", pady=4)
        self.action(sidebar, "Build preview", self.preview)
        tk.Frame(sidebar, height=1, bg=LINE).pack(fill="x", pady=16)
        label(sidebar, "Quick run", 18, True).pack(anchor="w")
        self.steps = self.control(sidebar, "Steps", "20000", [5000, 20000, 50000, 100000])
        self.temp = self.control(sidebar, "Temperature", "1.0")
        self.seed = self.control(sidebar, "Seed", "198098")
        label(sidebar, "Langevin + NVE    ·    damp 2.37\nΔt 0.002 τ    ·    5,000 warm-up steps",
              12, color=MUTED, justify="left").pack(anchor="w", pady=(10, 4))
        self.action(sidebar, "Run & analyze", lambda: self.start(True), True)
        self.action(sidebar, "Export inputs", lambda: self.start(False))
        dest = label(sidebar, "Change output location…", 12, True, ACCENT, cursor="hand2")
        dest.pack(pady=(10, 0))
        dest.bind("<Button-1>", self.choose_path)

        main = tk.Frame(body, bg=WHITE, padx=14, pady=16)
        main.grid(row=0, column=1, sticky="nsew", padx=12)
        top = tk.Frame(main, bg=WHITE)
        top.pack(fill="x")
        self.title = label(top, "", 22, True)
        self.title.pack(side="left")
        self.toggle = tk.Checkbutton(top, text="Bond energy", bg=WHITE, activebackground=WHITE,
                                    fg=INK, font=("Segoe UI", -13), command=self.draw,
                                    variable=self.heat, state="disabled", cursor="hand2")
        self.toggle.pack(side="right")
        self.info = label(main, "", 13, color=MUTED)
        self.info.pack(anchor="w", pady=(5, 0))
        self.stats = label(main, "", 13, True, ACCENT, justify="center")
        self.stats.pack(side="bottom", pady=(12, 0))
        tk.Frame(main, height=1, bg=LINE).pack(side="bottom", fill="x", pady=(13, 0))
        self.legend = label(main, "", 13, color=INK)
        self.legend.pack(side="bottom")
        label(main, "Drag to rotate   ·   Double-click to reset", 12, color=MUTED).pack(
            side="bottom", pady=(0, 10))
        self.view = tk.Canvas(main, bg=WHITE, width=1, height=1, highlightthickness=0, cursor="fleur")
        self.view.pack(fill="both", expand=True)
        self.view.bind("<ButtonPress-1>", self.begin_drag)
        self.view.bind("<Double-Button-1>", self.reset)
        self.view.bind("<B1-Motion>", self.drag)

        right = tk.Frame(body, bg=BG)
        right.grid(row=0, column=2, sticky="nsew")
        for key, title, caption in [
                ("msd", "Center-of-mass MSD", "Unwrapped coordinates  ·  multiple time origins"),
                ("histogram", "Bond energy distribution", "One time average per bond  ·  FENE + WCA")]:
            panel = tk.Frame(right, bg=WHITE, padx=12, pady=12)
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

    def control(self, parent, title, value, options=None):
        row = tk.Frame(parent, bg=WHITE)
        row.pack(fill="x", pady=(9, 0))
        label(row, title, 13).pack(side="left", padx=(0, 12))
        widget = ttk.Combobox(row, width=10, values=options, font=("Segoe UI", -14)) if options else ttk.Entry(
            row, width=12, font=("Segoe UI", -14))
        widget.insert(0, value)
        widget.pack(side="right", ipady=3)
        self.inputs.append(widget)
        return widget

    def action(self, parent, title, fn, primary=False):
        b = button(parent, title, fn, primary)
        b.pack(fill="x", pady=(8, 0))
        self.inputs.append(b)

    def update_variants(self, event=None):
        if self.busy:
            return
        n = self.n.get().strip()
        if n.isdigit() and int(n) in CATALOG:
            self.v.configure(values=list(range(1, len(CATALOG[int(n)])+1)))
            if self.cage is None or self.cage.n != int(n):
                self.v.set("1")
                self.preview()

    def preview(self, event=None):
        if self.busy:
            return False
        try:
            n, variant = int(self.n.get()), int(self.v.get())
            cage = build(n, variant)
        except ValueError as exc:
            self.status.configure(text=str(exc), fg="#aa402e")
            return False
        self.v.configure(values=list(range(1, len(CATALOG[n])+1)))
        self.cage, self.result = cage, None
        self.msd_caption.configure(text=self.default_caption)
        self.heat.set(False)
        self.toggle.configure(state="disabled")
        self.title.configure(text=f"MP{n}   /   {variant:02d}")
        self.info.configure(text=f"{n} nodes    ·    {len(cage.edges)} bonds    ·    {cage.contacts} pentagon pairs")
        self.stats.configure(text="Topology verified\nClosed surface   ·   3 bonds per node")
        self.status.configure(text="Ready   /   Build a model or start a short LAMMPS check.", fg=ACCENT)
        self.redraw()
        return True

    def start(self, run):
        if not self.preview():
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
        self.busy = True
        for widget in self.inputs:
            widget.configure(state="disabled")
        self.status.configure(text="Running LAMMPS   /   Minimization, warm-up and sampling…")
        self.job = self.pool.submit(simulate, self.folder)
        self.root.after(100, self.finish)

    def finish(self):
        if not self.job.done():
            self.root.after(100, self.finish)
            return
        self.busy = False
        for widget in self.inputs:
            widget.configure(state="normal")
        try:
            self.result = self.job.result()
            save_images(self.folder, self.cage, self.result)
        except Exception as exc:
            self.error(exc)
            return
        summary = self.result["summary"]
        self.toggle.configure(state="normal")
        self.heat.set(True)
        fit = summary["diffusion_3d"]
        if fit["D_sigma2_per_tau"] is not None:
            self.msd_caption.configure(text=(
                f"Dashed fit   {fit['start_tau']:.1f}–{fit['end_tau']:.1f} τ    ·    R² {fit['r2']:.3f}"))
        self.stats.configure(text=f"Mean Rg   {summary['mean_rg']:.3f} σ     ·     Max bond   {summary['max_bond']:.3f} σ"
                                  f"\nMean bond energy   {summary['mean_bond_energy']:.3f} ε")
        self.status.configure(text=f"{summary['status'].capitalize()}   /   {summary['frames']} frames   ·   {self.folder.name}",
                              fg="#a85214" if summary["warnings"] else ACCENT)
        self.redraw()
        if summary["warnings"]:
            messagebox.showwarning("Check the run log", "\n".join(summary["warnings"][:5]))

    def error(self, exc):
        self.status.configure(text="Check failed   /   " + str(exc)[:70], fg="#aa402e")
        messagebox.showerror("MP Studio", str(exc))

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

    def draw(self):
        w, h = self.view.winfo_width(), self.view.winfo_height()
        if not self.cage or min(w, h) < 20:
            return
        energy = self.heat.get() and self.result is not None
        mount(self.view, particle(self.cage, self.result, self.yaw, self.pitch, (w, h), energy))
        if energy:
            en = self.result["energy"]
            text = f"Violet   {en.min():.2f} ε     →     Gold   {en.max():.2f} ε"
        else:
            text = f"12 pentagons (apricot)     ·     {self.cage.n//2-10} hexagons (ivory)"
        self.legend.configure(text=text)

    def begin_drag(self, event):
        self.origin = event.x, event.y

    def drag(self, event):
        x, y = self.origin
        self.yaw += (event.x-x)*.012
        self.pitch += (event.y-y)*.012
        self.begin_drag(event)
        self.draw()

    def reset(self, event):
        self.begin_drag(event)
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
    parser.add_argument("--isomer", type=int, default=1)
    parser.add_argument("--steps", type=int, default=20000)
    parser.add_argument("--temp", type=float, default=1.0)
    parser.add_argument("--seed", type=int, default=198098)
    parser.add_argument("--output", type=Path, default=ROOT / "runs")
    parser.add_argument("--run", action="store_true", help="Run LAMMPS after CLI export")
    args = parser.parse_args()
    if args.nodes is None:
        if len(sys.argv) > 1:
            parser.error("--nodes is required for command-line mode")
        root = tk.Tk()
        Studio(root)
        root.mainloop()
    else:
        cage = build(args.nodes, args.isomer)
        folder = export(cage, args.output, args.steps, args.temp, args.seed)
        print(folder, flush=True)
        save_images(folder, cage)
        if args.run:
            result = simulate(folder)
            save_images(folder, cage, result)
            print(result["summary"])


if __name__ == "__main__":
    main()
