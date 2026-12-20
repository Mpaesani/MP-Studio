"""Import checks. Optional reference files are read only and never fetched by tests."""
import json
import os
from pathlib import Path
import tempfile
import time
import unittest

import networkx as nx
import numpy as np
from scipy.spatial.transform import Rotation

from cage import build
from engine import export, executable, simulate
from external import aligned_rmsd, explanation, load_external, rescale
from isomers import Library
from structure_io import ComponentRequired


class ImportTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.c = build(60)
        self.xyz = self.root / "example.xyz"
        self.xyz.write_text("60\nscaled and translated\n" + "".join(
            f"C {x} {y} {z}\n" for x, y, z in 8*self.c.xyz+[3, 5, 1]))

    def test_xyz_scale(self):
        c, p = load_external(self.xyz)
        self.assertEqual(p["point_group"], "Ih")
        self.assertEqual(self.c.edges, c.edges)
        self.assertEqual(c.import_info["method"], "reciprocal neighbors")
        self.assertAlmostEqual(c.import_info["initial"]["mean_bond"], 1.39)
        self.assertLess(c.import_info["fidelity_rmsd_sigma"], 1e-10)
        keep = rescale(c, "original")
        np.testing.assert_allclose(keep.xyz, 8*self.c.xyz, atol=1e-11)
        self.assertFalse(keep.import_info["compatible"])
        with self.assertRaises(ValueError):
            export(keep, self.root / "blocked")
        self.assertFalse((self.root / "blocked").exists())
        np.testing.assert_array_equal(rescale(keep, "mp").xyz, c.xyz)
        self.assertIn("mutual", dict(explanation(c))["Connectivity"])

    def test_polygon_imports(self):
        pos = [" ".join(map(str, point)) for point in self.c.xyz]
        obj = self.root / "c.obj"
        obj.write_text("".join(f"v {p}\n" for p in pos) + "".join(
            "f "+" ".join(f"{i-60}/1" for i in f)+"\n" for f in self.c.faces))
        wrl = self.root / "c.wrl"
        wrl.write_text("Shape { geometry IndexedFaceSet { coord Coordinate { point ["
                       + ", ".join(pos) + "] } coordIndex ["
                       + ", ".join(str(i) for f in self.c.faces for i in f+[-1]) + "] } }")
        for path in (obj, wrl):
            self.assertEqual(load_external(path)[0].edges, self.c.edges)
        obj.write_text(obj.read_text() + "f 1 2 3\n")
        with self.assertRaises(ValueError):
            load_external(obj)

    def test_pdb(self):
        path = self.root/"c.pdb"
        points = "".join(f"HETATM{k:5d}  C   60C A 101    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C\n"
                         for k, (x, y, z) in enumerate(self.c.xyz, 101))
        points += "HETATM  999  O   HOH B 123      10.000  20.000  30.000  1.00  0.00           O\n"
        bonds = "".join(f"CONECT{a+101:5d}{b+101:5d}{b+101:5d}\nCONECT{b+101:5d}{a+101:5d}\n"
                        for a, b in self.c.edges)
        path.write_text(points+bonds)
        cage, _ = load_external(path)
        self.assertEqual(cage.edges, self.c.edges)
        self.assertEqual(cage.import_info["node_ids"], list(range(101, 161)))
        self.assertIn("1 excluded", cage.import_info["selection"])
        path.write_text(points+"CONECT  101  102\n")
        with self.assertRaisesRegex(ValueError, "distinct bonds"):
            load_external(path)
        path.write_text(points)
        self.assertEqual(load_external(path, component="60C:A:101")[0].edges, self.c.edges)
        other = "".join(f"HETATM{k:5d}  C   60C B 102    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C\n"
                        for k, (x, y, z) in enumerate(self.c.xyz, 201))
        path.write_text(points+other)
        with self.assertRaises(ComponentRequired):
            load_external(path)
        self.assertEqual(load_external(path, component="60C:B:102")[0].import_info["node_ids"][0], 201)

    def test_roundtrip(self):
        folder = export(self.c, self.root)
        file = folder/"MP60.data"
        c, _ = load_external(file)
        self.assertEqual(c.edges, self.c.edges)
        np.testing.assert_allclose(c.xyz, self.c.xyz, atol=1e-10)
        out = export(c, self.root)
        self.assertIn("Kabsch", (out/"import_recipe.txt").read_text(encoding="utf-8"))
        self.assertNotIn("brownian", (out/"run.in").read_text().lower())
        model = out/"model.json"
        restored, _ = Library().restore(model)
        np.testing.assert_array_equal(c.xyz, restored.xyz)
        self.assertEqual(c.edges, restored.edges)
        raw = json.loads(model.read_text())
        raw["edges"][0] = raw["edges"][1]
        model.write_text(json.dumps(raw))
        with self.assertRaises(ValueError):
            Library().restore(model)

    def test_alignment(self):
        x = self.c.xyz
        y = Rotation.from_rotvec([.3, .7, .1]).apply(x) + [2, -4, 17]
        self.assertAlmostEqual(aligned_rmsd(x, y), 0.)
        self.assertGreater(aligned_rmsd(x, y*1.1), .3)
        y[:, 0] *= -1
        self.assertGreater(aligned_rmsd(x, y), 1.)

    def test_reject_bad_inputs(self):
        rows = self.xyz.read_text().splitlines()
        for bad in (rows[:-1], rows[:2]+[rows[2]]*60, rows[:2]+["C inf 2 1"]+rows[3:],
                    rows[:-1]+["C 400 400 400"]):
            self.xyz.write_text("\n".join(bad))
            with self.assertRaises(ValueError):
                load_external(self.xyz)

    @unittest.skipUnless(executable(), "LAMMPS not installed")
    def test_retention(self):
        c, _ = load_external(self.xyz)
        folder = export(c, self.root, steps=1000)
        run = simulate(folder)
        stats = run["summary"]["shape_retention"]
        series = np.loadtxt(folder/"retention.csv", delimiter=",", skiprows=1)
        self.assertEqual(series.shape, (21, 3))
        self.assertAlmostEqual(series[-1, 1], aligned_rmsd(c.xyz, run["xyz"]))
        self.assertAlmostEqual(stats["final_relative"], series[-1, 2])
        self.assertAlmostEqual(stats["mean_rmsd_sigma"], series[:, 1].mean())
        self.assertFalse(run["summary"]["warnings"])

    @unittest.skipUnless(os.getenv("MP_IMPORT_TEST_DIR"), "Optional reference files")
    def test_sources(self):
        base = Path(os.environ["MP_IMPORT_TEST_DIR"])
        for name, n in [("MP60.data", 60), ("5ET3.pdb", 60), ("c540f.wrl", 540)]:
            with self.subTest(name=name):
                c, props = load_external(base/name)
                self.assertEqual((c.n, len(c.edges), len(c.faces)), (n, 3*n//2, n//2+2))
                self.assertEqual(props["point_group"], "Ih")
                self.assertTrue(c.import_info["compatible"])
                self.assertEqual(sum(len(f)==5 for f in c.faces), 12)
                if n == 60:
                    self.assertTrue(nx.is_isomorphic(nx.Graph(self.c.edges), nx.Graph(c.edges)))
                if name == "5ET3.pdb":
                    self.assertIn("60C:A:101", c.import_info["selection"])
                    self.assertEqual(c.import_info["node_ids"], list(range(449, 509)))
                elif name == "MP60.data":
                    self.assertEqual(c.import_info["scale"], 1.)

    @unittest.skipUnless(os.getenv("MP_GUI"), "Optional Tk window")
    def test_import_gui(self):
        import tkinter as tk
        from studio import Studio
        root = tk.Tk()
        self.addCleanup(root.destroy)
        root.attributes("-alpha", 0)
        app = Studio(root)
        self.addCleanup(app.pool.shutdown)
        errors = []
        root.report_callback_exception = lambda *exc: errors.append(str(exc))
        root.geometry("1000x660")
        app.path = self.root
        app.error = lambda exc: errors.append(str(exc))

        def wait():
            until = time.monotonic()+15
            while app.busy and time.monotonic() < until:
                root.update()
                time.sleep(.025)
            root.update()
            self.assertFalse(app.busy)
            self.assertEqual(errors, [])

        original = app.cage
        app.help_btn.invoke()
        self.assertIn("remeshing", app.theory.content["Connectivity"])
        app.import_structure(self.xyz)
        wait()
        self.assertEqual(app.cage.n, 60)
        self.assertEqual(app.tabs[2]["text"], "Import details")
        for key, btn in app.theory.buttons.items():
            btn.invoke()
            self.assertEqual(key, app.theory.topic["text"])
            self.assertTrue(app.theory.text.get("1.0", "end").strip())
        self.assertGreaterEqual(app.dest.winfo_height(), app.dest.winfo_reqheight())
        app.theory.scale.current(1)
        app.change_scale()
        self.assertEqual(app.md_actions[1]["state"], "disabled")
        app.theory.scale.current(0)
        app.change_scale()
        app.md_actions[1].invoke()
        self.assertTrue((app.folder/"model.json").exists())
        if executable():
            app.steps.set(1000)
            app.md_actions[0].invoke()
            wait()
            app.tabs[2].invoke()
            self.assertIn("RMSD/Rg", app.theory.metrics["Shape retention"]["text"])
        app.build_btn.invoke()
        root.update()
        self.assertEqual((original.n, original.variant), (app.cage.n, app.cage.variant))
        self.assertFalse(app.cage.import_info)
        self.assertEqual(app.tabs[2]["text"], "Find isomers")
        self.assertTrue(app.groups.winfo_ismapped())
        if os.getenv("MP_IMPORT_TEST_DIR"):
            app.import_structure(Path(os.environ["MP_IMPORT_TEST_DIR"])/"c540f.wrl")
            wait()
            app.mode.set("Equivalent faces")
            app.change_view()
            root.update()
            for yaw in (0., 1.57, 3.14, 4.71):
                app.yaw = yaw
                app.draw()
                indices = np.asarray(app.hit_map)[::2, ::2]
                if indices.max() > 255:
                    break
            self.assertGreater(indices.max(), 255)
            y, x = np.unravel_index(indices.argmax(), indices.shape)
            for event in ("<ButtonPress-1>", "<ButtonRelease-1>"):
                app.view.event_generate(event, x=int(x), y=int(y))
            root.update()
            self.assertEqual(app.selected_face, indices.max()-1)
        self.assertFalse(errors)
