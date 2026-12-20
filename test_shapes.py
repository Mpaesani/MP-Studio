"""Shape Library regressions. Real LAMMPS settings come from the standard exporter."""
from hashlib import sha256
import json
import os
from pathlib import Path
import tempfile
import time
import unittest

import numpy as np

from cage import build
from engine import export
from external import explanation
from isomers import Library
from remesh import remesh
from shapes import SHAPES, build_shape, mesh, obj_bytes, parameters


class ShapeLibraryTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def test_defaults(self):
        for key in SHAPES:
            with self.subTest(key=key):
                c, props = build_shape(key)
                d = c.import_info
                self.assertEqual((c.n, len(c.edges), len(c.faces)), (180, 270, 92))
                self.assertTrue(np.all(np.bincount(np.ravel(c.edges)) == 3))
                self.assertEqual(sum(6-len(f) for f in c.faces), 12)
                self.assertEqual(d["parameters"], parameters(key))
                self.assertTrue(d["compatible"])
                self.assertLess(d["relative_error"], .08)
                self.assertIn("target.obj", dict(explanation(c))["Source"])

    def test_switches(self):
        for key, bad in [("sphere", {"height": 1}), ("star", {"tips": 4.5}),
                         ("banana", {"bend": float("nan")}), ("u", {"arms": -1}),
                         ("helix", {"pitch": 0}), ("capsule", {"aspect": True}), ("bad", {})]:
            with self.assertRaises(ValueError):
                build_shape(key, 180, bad)
        with self.assertRaises(ValueError):
            build_shape("sphere", 22)
        low, _ = mesh("banana", {"bend": 45})
        high, _ = mesh("banana", {"bend": 230})
        self.assertGreater(np.linalg.norm(low[0]-low[-1]), np.linalg.norm(high[0]-high[-1]))
        self.assertEqual(obj_bytes("star", {}).decode("ascii"),
                         (Path(__file__).parent/"examples"/"Star.obj").read_text())

    def test_recipe_and_physics(self):
        c, _ = build_shape("ellipsoid", 120, {"length": 2.2, "height": .6})
        folder = export(c, self.root)
        baseline = export(build(120), self.root)
        self.assertEqual((folder/"run.in").read_text().splitlines()[1:],
                         (baseline/"run.in").read_text().splitlines()[1:])
        self.assertEqual(sha256((folder/"target.obj").read_bytes()).hexdigest(), c.import_info["sha256"])
        rebuilt, _ = remesh(folder/"target.obj", 120)
        np.testing.assert_allclose(rebuilt.xyz, c.xyz, atol=1e-10)
        saved = folder/"model.json"
        restored, _ = Library().restore(saved)
        self.assertEqual(restored.import_info["parameters"], c.import_info["parameters"])
        np.testing.assert_allclose(restored.xyz, c.xyz, atol=1e-10)
        data = json.loads(saved.read_text())
        data["import_info"]["parameters"]["length"] = 1.2
        saved.write_text(json.dumps(data))
        with self.assertRaisesRegex(ValueError, "Inconsistent library"):
            Library().restore(saved)

    def test_profile(self):
        c, _ = build_shape("biconcave", 240)
        d = c.import_info["thickness"]
        self.assertAlmostEqual(d["target_ratio"], .31570655, places=6)
        self.assertTrue(0 < d["center_sigma"] < d["rim_sigma"])
        self.assertAlmostEqual(d["fit_ratio"], d["center_sigma"]/d["rim_sigma"])
        folder = export(c, self.root)
        model = json.loads((folder/"model.json").read_text())
        model["import_info"]["thickness"]["fit_ratio"] = 500
        (folder/"model.json").write_text(json.dumps(model))
        restored, _ = Library().restore(folder/"model.json")
        self.assertAlmostEqual(restored.import_info["thickness"]["fit_ratio"], d["fit_ratio"])
        self.assertIn("Center / rim", dict(explanation(c))["Shape fidelity"])

    @unittest.skipUnless(os.getenv("MP_GUI"), "Optional window test")
    def test_library_gui(self):
        import tkinter as tk
        from studio import Studio
        root = tk.Tk()
        self.addCleanup(root.destroy)
        root.attributes("-alpha", 0)
        app = Studio(root)
        errors = []
        app.error = lambda exc: errors.append(str(exc))
        root.report_callback_exception = lambda *exc: errors.append(str(exc))
        root.geometry("1000x660")
        root.update()
        app.shapes_btn.invoke()
        d = app.shape_dialog
        d.window.attributes("-alpha", 0)
        root.update()
        for key, button in d.buttons.items():
            button.invoke()
            root.update()
            self.assertTrue(button.winfo_ismapped())
            self.assertEqual(d.key, key)
            self.assertTrue(d.build.winfo_ismapped())
        d.buttons["banana"].invoke()
        root.update()
        d.sliders["bend"].set(140)
        d.nodes.set(120)
        root.update()
        d.build.invoke()
        until = time.monotonic()+25
        while app.busy and time.monotonic() < until:
            root.update()
            time.sleep(.025)
        root.update()
        self.assertFalse(app.busy)
        self.assertEqual(errors, [])
        self.assertEqual(app.cage.import_info["parameters"]["bend"], 140)
        self.assertEqual(app.cage.n, 120)
        app.generate_btn.invoke()
        d = app.shape_dialog
        d.window.attributes("-alpha", 0)
        self.assertEqual(d.sliders["bend"].get(), 140)
        self.assertEqual(d.nodes.get(), "120")
        d.reset()
        self.assertEqual(d.sliders["bend"].get(), 190)
        d.window.destroy()
        app.back_to_catalogue()
        self.assertIsNone(app.cage.import_info)
        self.assertEqual(errors, [])
