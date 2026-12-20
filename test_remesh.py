"""Shape fitting tests with synthetic surfaces and optional local reference files."""
from collections import Counter
import json
import os
from pathlib import Path
import tempfile
import time
import unittest
from unittest.mock import patch

import networkx as nx
import numpy as np
from scipy.spatial import ConvexHull

from engine import export, executable
from external import explanation, load_external
from isomers import Library
from properties import symmetry_features
from remesh import envelope, radii, remesh, sphere
from structure_io import pdb_shape, read_structure


class ShapeTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.cloud = self.root / "ellipsoid.xyz"
        self.cloud.write_text("301\nellipsoid\n" + "".join(
            f"X {x} {y} {z}\n" for x, y, z in sphere(301)*[1.9, 1.12, 1]+[3, -1, 4]))

    def waist(self):
        path = self.root / "waist.obj"
        d = sphere(240)
        p = d*(1-.38*np.exp(-16*(d[:, 2:]-.18)**2))*[1, .9, 1.56]
        with path.open("w") as out:
            for a in p:
                print("v", *a, file=out)
            for a, b, c in ConvexHull(d).simplices:
                if np.linalg.det(p[[a, b, c]]) < 0:
                    b, c = c, b
                print("f", a+1, b+1, c+1, file=out)
        return path

    def test_new_graph(self):
        with self.assertRaises(ValueError):
            load_external(self.cloud)
        c, p = remesh(self.cloud)
        self.assertEqual((c.n, len(c.edges), len(c.faces)), (180, 270, 92))
        graph = nx.Graph(c.edges)
        self.assertEqual(set(dict(graph.degree).values()), {3})
        self.assertEqual(sum(6-len(f) for f in c.faces), 12)
        self.assertFalse(c.classical)
        self.assertIsNone(p["isolated_pentagon_rule"])
        self.assertTrue(c.import_info["compatible"])
        self.assertLess(c.import_info["relative_error"], .06)
        self.assertGreater(p["initial"]["rms1_sigma"], 1.5*p["initial"]["rms3_sigma"])
        self.assertEqual(len(symmetry_features(c)[0]), 92)
        self.assertIn("1,024", dict(explanation(c))["Shape fidelity"])

    def test_concavity(self):
        path = self.waist()
        with self.assertRaises(ValueError):
            load_external(path)
        raw, _ = read_structure(path, arbitrary=True)
        tri, origin, surface = envelope(raw, "auto")
        self.assertEqual(surface, "mesh")
        convex, center, _ = envelope(raw, "convex")
        direction = np.array([[1., 0, 0]])
        self.assertLess(radii(tri, direction)[0], .9*radii(convex+center-origin, direction)[0])
        c, _ = remesh(path)
        self.assertLess(c.import_info["relative_error"], .07)
        self.assertTrue(c.import_info["compatible"])
        path.write_text("\n".join(path.read_text().splitlines()[:-1]))
        with self.assertRaisesRegex(ValueError, "closed"):
            remesh(path)

    def test_classical(self):
        c, p = remesh(self.cloud, 60, "classical")
        self.assertEqual(Counter(map(len, c.faces)), {5: 12, 6: 20})
        self.assertEqual(p["point_group"], "Ih")
        self.assertTrue(c.import_info["compatible"])
        self.roundtrip(c)

    def roundtrip(self, c):
        folder = export(c, self.root)
        path = folder / "model.json"
        saved = json.loads(path.read_text())
        profile = np.loadtxt(folder/"radial_profile.csv", delimiter=",", skiprows=1)
        self.assertEqual(profile.shape, (1024, 6))
        self.assertAlmostEqual(np.linalg.norm(profile[:, 5])/np.linalg.norm(profile[:, 3]),
                               c.import_info["relative_error"])
        self.assertNotIn("node_ids", saved["import_info"])
        if not c.classical:
            self.assertIsNone(saved["possible_isomers"])
        self.assertIn("reference_radii", (folder/"import_recipe.txt").read_text(encoding="utf-8"))
        self.assertIn("langevin 1.0 1.0 2.37", (folder/"run.in").read_text())
        saved["import_info"]["relative_error"] = 999
        path.write_text(json.dumps(saved))
        rebuilt, _ = Library().restore(path)
        np.testing.assert_allclose(rebuilt.xyz, c.xyz, atol=1e-12)
        self.assertEqual(rebuilt.edges, c.edges)
        self.assertAlmostEqual(rebuilt.import_info["relative_error"], c.import_info["relative_error"])
        for key, bad in (("reference_radii", [0.]*1024), ("offset", [0, 0, 999]), ("scale", -1)):
            data = json.loads(json.dumps(saved))
            data["import_info"][key] = bad
            path.write_text(json.dumps(data))
            with self.assertRaises(ValueError):
                Library().restore(path)
        saved["edges"][1] = saved["edges"][0]
        path.write_text(json.dumps(saved))
        with self.assertRaises(ValueError):
            Library().restore(path)

    def test_roundtrip(self):
        self.roundtrip(remesh(self.cloud, 120)[0])

    def test_reject(self):
        for args in [(21,), (22,), (242,), (24, "bad"), (60, "adaptive", "mesh")]:
            with self.assertRaises(ValueError):
                remesh(self.cloud, *args)
        self.cloud.write_text("4\nflat\nC 0 0 0\nC 1 0 0\nC 0 1 0\nC 1 1 0\n")
        with self.assertRaisesRegex(ValueError, "non-coplanar"):
            remesh(self.cloud)

    def test_pdb_selection(self):
        text = "\n".join([
            "ATOM      1  CA  ALA A   1       0.000   0.000   1.000",
            "ATOM      2  H   ALA A   1       0.000   0.000   2.000",
            "ATOM      3  CA  ALA B   1       0.000   1.000   1.000",
            "HETATM    4  O   HOH B   2       1.000   1.000   1.000",
            "HETATM    5  C   LIG C   1       0.000   0.000   1.000",
            "ENDMDL",
            "ATOM      6  CA  ALA A   1       0.000   0.000   1.000"])
        self.assertEqual(set(pdb_shape(text, None).points), {1, 3})
        self.assertEqual(set(pdb_shape(text, "B").points), {3})
        self.assertEqual(set(pdb_shape(text, "C").points), {5})

    @unittest.skipUnless(os.getenv("MP_IMPORT_TEST_DIR"), "Optional PDB reference")
    def test_pdb(self):
        path = Path(os.environ["MP_IMPORT_TEST_DIR"])/"5ET3.pdb"
        for method in ("adaptive", "classical"):
            c, _ = remesh(path, 180, method)
            self.assertEqual(c.import_info["sites"], 446)
            self.assertTrue(c.import_info["compatible"])
            self.assertLess(c.import_info["relative_error"], .13)

    @unittest.skipUnless(os.getenv("MP_GUI"), "Optional Tk window")
    def test_dialog(self):
        import tkinter as tk
        from studio import Studio
        root = tk.Tk()
        self.addCleanup(root.destroy)
        root.attributes("-alpha", 0)
        app = Studio(root)
        self.addCleanup(app.pool.shutdown)
        errors = []
        root.report_callback_exception = lambda *exc: errors.append(str(exc))
        app.error = lambda exc: errors.append(str(exc))
        app.path = self.root
        root.geometry("1000x660")
        root.update()

        def wait():
            until = time.monotonic()+25
            while app.busy and time.monotonic() < until:
                root.update()
                time.sleep(.025)
            root.update()
            self.assertFalse(app.busy)
            self.assertEqual(errors, [])

        with patch("studio.filedialog.askopenfilename", return_value=str(self.cloud)):
            app.remesh_btn.invoke()
        dialog = root.grab_current()
        dialog.attributes("-alpha", 0)
        root.update()
        next(w for w in dialog.winfo_children() if isinstance(w, tk.Button)).invoke()
        wait()
        self.assertEqual(app.cage.source, "remesh")
        self.assertEqual(str(app.theory.scale["state"]), "disabled")
        self.assertIn("Radial error", app.theory.metrics["Shape fidelity"]["text"])
        for btn in app.theory.buttons.values():
            btn.invoke()
        for view in app.mode["values"]:
            app.mode.set(view)
            app.change_view()
        app.steps.set(1000)
        app.start(bool(executable()))
        wait()
        self.assertTrue((app.folder/"model.json").exists())
        if executable():
            self.assertTrue((app.folder/"retention.csv").exists())
            app.mode.set("Target overlay")
            app.change_view()
            self.assertIn("Initial fit", app.info["text"])
        app.back_to_catalogue()
        self.assertIsNone(app.cage.import_info)
        self.assertNotIn("Target overlay", app.mode["values"])
        wait()
