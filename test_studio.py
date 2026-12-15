"""Run with python -m unittest -v in this folder. Extra tests via MP_FULL and MP_GUI."""
import os
from pathlib import Path
import tempfile
import time
import unittest
from zipfile import ZipFile

import networkx as nx
import numpy as np

from cage import CATALOG, build, topology
from engine import export, simulate, msd, executable, diffusion_3d


class Tests(unittest.TestCase):
    def test_sizes(self):
        self.assertEqual(set(CATALOG), {20, *range(24, 241, 2)})
        for n in (16, 21, 22, 242):
            with self.assertRaises(ValueError):
                build(n)
        with self.assertRaises(ValueError):
            topology(52, [1]*12)

    def test_catalog(self):
        sizes = CATALOG if os.getenv("MP_FULL") else (20, 24, 36, 52, 60, 180, 240)
        for n in sizes:
            for i, pent in enumerate(CATALOG[n], 1):
                with self.subTest(n=n, variant=i):
                    cage = build(n, i)
                    self.assertEqual(len(cage.edges), 3*n//2)
                    self.assertEqual(sorted(map(len, cage.faces)), [5]*12+[6]*(n//2-10))
                    self.assertTrue(np.all(np.isfinite(cage.xyz)))
                    self.assertEqual(cage.spiral, pent)

    def test_reference(self):
        path = Path(__file__).resolve().parents[1] / "MetaParticle-main.zip"
        if not path.exists():
            self.skipTest("Original MP60 not present")
        with ZipFile(path) as archive:
            bonds = archive.read("MetaParticle-main/MP60.data").decode().split("Bonds")[1]
        g = nx.Graph()
        for row in bonds.strip().splitlines():
            _, _, a, b = map(int, row.split())
            g.add_edge(a, b)
        current = build(60)
        self.assertEqual(current.contacts, 0)
        self.assertTrue(nx.is_isomorphic(g, nx.Graph(current.edges)))

    def test_files(self):
        with tempfile.TemporaryDirectory() as root:
            cage = build()
            folder = export(cage, root)
            code = (folder/"run.in").read_text().lower()
            self.assertNotIn("brownian", code)
            self.assertIn("langevin 1.0 1.0 2.37 198099", code)
            self.assertIn("fix integrate all nve", code)
            self.assertNotIn("fix momentum", code)
            self.assertIn("78 bonds", (folder/"MP52.data").read_text())
            self.assertNotEqual(export(cage, root), folder)
            for args in [(21, 1, 200), (1000, -1, 200), (1000, 1, 0)]:
                with self.assertRaises(ValueError):
                    export(cage, root, *args)

    def test_origins(self):
        com = np.array([[0, 0, 0], [1, 0, 0], [2, 0, 0], [5, 0, 0]])
        np.testing.assert_allclose(msd(com), [0, 11/3, 10])

    def test_diffusion(self):
        t = np.arange(201) * 0.1
        y = 6 * 0.04 * t - 0.32
        y[t < 7.11] = 0  # Early-time transient must stay out of the fit.
        y[t > 14.22] = 22
        fit = diffusion_3d(t, y, 2.37, 40)
        self.assertAlmostEqual(fit["D_sigma2_per_tau"], .04)
        self.assertAlmostEqual(fit["intercept_sigma2"], -.32)
        self.assertAlmostEqual(fit["r2"], 1.)
        self.assertEqual(fit["points"], 71)
        self.assertEqual(diffusion_3d(t[:51], y[:51], 2.37, 10)["status"], "too short")
        for curve in (-t, t*0):
            self.assertIsNone(diffusion_3d(t, curve, 2.37, 40)["D_sigma2_per_tau"])
        self.assertEqual(diffusion_3d(t, t+3*np.sin(10*t), 2.37, 40)["status"], "weak fit")

    @unittest.skipUnless(executable(), "LAMMPS not installed")
    def test_lammps(self):
        with tempfile.TemporaryDirectory() as root:
            for n, v in [(20, 1), (52, 1), (52, 2), (52, 3), (52, 4), (60, 1), (240, 1)]:
                with self.subTest(n=n, variant=v):
                    folder = export(build(n, v), root, steps=5000)
                    r = simulate(folder)
                    self.assertEqual(r["summary"]["frames"], 101)
                    self.assertEqual(r["summary"]["diffusion_3d"]["status"], "too short")
                    self.assertFalse(r["summary"]["warnings"])
                    self.assertEqual(len(r["energy"]), 3*n//2)
                    self.assertGreater(r["msd"][-1], 0)
                    # Compare the first frame's LAMMPS bond energy to FENE + WCA.
                    d, e = np.loadtxt(folder/"bonds.dump", skiprows=9,
                                      max_rows=3*n//2, usecols=(2, 3)).T
                    wca = np.where(d < 2**(1/6), 4*(d**-12-d**-6)+1, 0)
                    np.testing.assert_allclose(e, -15*1.8**2*np.log1p(-(d/1.8)**2)+wca)

    @unittest.skipUnless(os.getenv("MP_GUI"), "Optional window test")
    def test_gui(self):
        import tkinter as tk
        from studio import Studio
        root = tk.Tk()
        root.attributes("-alpha", 0)
        self.addCleanup(root.destroy)
        with tempfile.TemporaryDirectory() as path:
            app = Studio(root)
            app.path = Path(path)
            root.update()
            app.n.set(60)
            app.update_variants()
            self.assertEqual(app.cage.contacts, 0)
            app.n.set(52)
            app.update_variants()
            app.start(False)
            self.assertTrue((app.folder/"particle.png").is_file())
            app.start(True)
            deadline = time.monotonic()+30
            while app.busy and time.monotonic() < deadline:
                root.update()
                time.sleep(.025)
            self.assertTrue(app.heat.get())
            self.assertTrue((app.folder/"energy_map.png").is_file())
            self.assertEqual(app.result["summary"]["frames"], 401)
            self.assertIn("Dashed fit", app.msd_caption.cget("text"))
            self.assertGreater(app.result["summary"]["diffusion_3d"]["D_sigma2_per_tau"], 0)
            for w, h in [(1180, 730), (1000, 660)]:
                root.geometry(f"{w}x{h}")
                root.update()
                app.redraw()
                self.assertGreater(app.view.winfo_height(), 200)
                self.assertGreater(app.charts["msd"].winfo_width(), 220)
                for widget in app.inputs:
                    self.assertTrue(widget.winfo_ismapped())
                print("GUI", w, h, app.view.winfo_width(), app.view.winfo_height(),
                      app.charts["msd"].winfo_width(), app.charts["msd"].winfo_height())


if __name__ == "__main__":
    unittest.main()
