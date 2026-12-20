"""V0.8 direct mesh fitting, point-only input and unchanged MD."""
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from engine import export
from isomers import Library
from remesh import envelope, overlay_points, remesh
from structure_io import read_structure
from surface import Surface, intersections

EXAMPLES = Path(__file__).parent/"examples"


class SurfaceTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def test_examples(self):
        for name in ("Banana", "Star", "U"):
            with self.subTest(name=name):
                c, props = remesh(EXAMPLES/(name+".obj"))
                info = c.import_info
                self.assertIn("target_cells", info)
                self.assertNotIn("reference_radii", info)
                self.assertEqual((c.n, len(c.edges), len(c.faces)), (180, 270, 92))
                self.assertTrue(np.all(np.bincount(np.ravel(c.edges)) == 3))
                self.assertEqual(sum(6-len(f) for f in c.faces), 12)
                self.assertTrue(info["compatible"])
                self.assertLess(info["relative_error"], .08)
                self.assertGreater(props["initial"]["volume_sigma3"], 0)
                if name == "U":
                    raw, _ = read_structure(EXAMPLES/"U.obj", arbitrary=True)
                    with self.assertRaisesRegex(ValueError, "Adaptive"):
                        envelope(raw, "mesh")
                    # The notch stays open. No bead or bond across the gap.
                    xyz = c.xyz+info["offset"]
                    upper = xyz[:, 1] > 0
                    self.assertGreater(upper.sum(), 30)
                    self.assertGreater(np.min(abs(xyz[upper, 0])), 1.)
                    self.assertFalse(any(upper[i] and upper[j] and xyz[i, 0]*xyz[j, 0] < 0
                                         for i, j in c.edges))

    def test_point_cloud(self):
        raw, _ = read_structure(EXAMPLES/"U.obj", arbitrary=True)
        path = self.root/"u.xyz"
        path.write_text(f"{len(raw.points)}\nU\n"+"".join(
            f"X {x} {y} {z}\n" for x, y, z in raw.points.values()))
        c, _ = remesh(path, surface="alpha")
        self.assertGreater(c.import_info["alpha_radius"], 0)
        self.assertTrue(c.import_info["compatible"])
        self.assertLess(c.import_info["relative_error"], .08)
        self.assertEqual(c.import_info["surface"], "alpha")
        self.assertGreater(np.min(abs(c.xyz[c.xyz[:, 1] > 1., 0])), 1.)
        with self.assertRaisesRegex(ValueError, "Adaptive"):
            remesh(path, method="classical", surface="alpha")

    def test_profile_and_restore(self):
        c, _ = remesh(EXAMPLES/"Banana.obj")
        folder = export(c, self.root)
        profile = np.loadtxt(folder/"surface_profile.csv", delimiter=",", skiprows=1)
        self.assertEqual(profile.shape, (2048, 8))
        np.testing.assert_array_equal(profile[:, 0], np.repeat([0, 1], 1024))
        np.testing.assert_allclose(np.linalg.norm(profile[:, 1:4]-profile[:, 4:7], axis=1),
                                   profile[:, -1], atol=1e-12)
        self.assertAlmostEqual(np.sqrt(np.mean(profile[:, -1]**2)), c.import_info["fidelity_rmsd_sigma"])
        self.assertFalse((folder/"radial_profile.csv").exists())
        self.assertIn("surface_profile.csv", (folder/"import_recipe.txt").read_text(encoding="utf-8"))
        path = folder/"model.json"
        data = json.loads(path.read_text())
        data["import_info"]["relative_error"] = 100
        path.write_text(json.dumps(data))
        rebuilt, _ = Library().restore(path)
        self.assertAlmostEqual(rebuilt.import_info["relative_error"], c.import_info["relative_error"])
        np.testing.assert_allclose(rebuilt.xyz, c.xyz, atol=1e-12)
        np.testing.assert_allclose(overlay_points(c), overlay_points(rebuilt), atol=1e-12)
        data["import_info"]["target_cells"][0][1] = -1
        path.write_text(json.dumps(data))
        with self.assertRaises(ValueError):
            Library().restore(path)

    def test_unrestrained_md(self):
        c, _ = remesh(EXAMPLES/"U.obj")
        folder = export(c, self.root)
        commands = [s for s in (folder/"run.in").read_text().splitlines() if s.startswith(
            ("fix ", "bond_style ", "pair_style ", "angle_style ", "dihedral_style ",
             "improper_style ", "pair_coeff ", "bond_coeff ", "include "))]
        self.assertEqual(commands, ["bond_style fene", "pair_style lj/cut 2.5",
                                    "pair_coeff 1 1 1.0 2.5", "bond_coeff 1 30.0 1.8 1.0 1.0",
                                    "fix bath all langevin 1.0 1.0 2.37 198099", "fix integrate all nve"])
        self.assertIn("180 atoms\n270 bonds\n1 atom types\n1 bond types", (folder/"MP180.data").read_text())

    def test_projection(self):
        tri = np.array([[[0., 0, 0], [1, 0, 0], [0, 1, 0]]])
        query = np.array([[.25, .25, 4], [.9, .9, 0], [0, -5, -2]])
        np.testing.assert_allclose(Surface(tri).closest(query), [[.25, .25, 0], [.5, .5, 0], [0, 0, 0]])
        cells = np.arange(6).reshape(2, 3)
        for triangle in ([[.25, .25, 1], [.25, .25, -1], [1, 0, 1]],
                         [[.1, .1, 0], [.2, .1, 0], [.1, .2, 0]]):
            with self.assertRaisesRegex(ValueError, "intersects"):
                intersections(np.concatenate((tri, [triangle])), cells)

    def test_split(self):
        path = self.root/"cube.obj"
        path.write_text("v -1 -1 -1\nv 1 -1 -1\nv 1 1 -1\nv -1 1 -1\n"
                        "v -1 -1 1\nv 1 -1 1\nv 1 1 1\nv -1 1 1\n"
                        "f 4 3 2 1\nf 5 6 7 8\nf 1 2 6 5\nf 2 3 7 6\nf 3 4 8 7\nf 4 1 5 8\n")
        c, _ = remesh(path, 60)
        self.assertEqual(len(c.edges), 90)
        self.assertTrue(c.import_info["compatible"])

    @unittest.skipUnless(os.getenv("MP_GUI"), "Optional window test")
    def test_gui(self):
        import tkinter as tk
        import time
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
        with patch("studio.filedialog.askopenfilename", return_value=str(EXAMPLES/"U.obj")):
            app.remesh_btn.invoke()
        dialog = root.grab_current()
        dialog.attributes("-alpha", 0)
        root.update()
        next(w for w in dialog.winfo_children() if isinstance(w, tk.Button)).invoke()
        until = time.monotonic()+20
        while app.busy and time.monotonic() < until:
            root.update()
            time.sleep(.025)
        root.update()
        self.assertFalse(app.busy)
        self.assertEqual(errors, [])
        self.assertIn("Surface error", app.theory.metrics["Shape fidelity"]["text"])
        self.assertIn("closest", app.theory.content["Shape fidelity"])
        app.mode.set("Target overlay")
        app.change_view()
        app.back_to_catalogue()
        self.assertIsNone(app.cage.import_info)
