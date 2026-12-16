"""Run with python -m unittest -v in this folder. Extra tests via MP_FULL and MP_GUI."""
import json
import os
from pathlib import Path
import tempfile
import time
import unittest
from zipfile import ZipFile

import networkx as nx
import numpy as np

from cage import CATALOG, CENSUS, GROUPS, PREVIEWS, build, default_variant, from_spiral, representatives, topology
from engine import export, simulate, msd, executable, diffusion_3d
from isomers import Library, indexed
from properties import Mesh, automorphisms, properties, symmetry_features
from spiral import canonical


class Tests(unittest.TestCase):
    def test_small_census(self):
        from audit_groups import census
        for n in (20, 24, 26, 28, 30, 32, 34, 36):
            self.assertEqual(dict(census(n)), CENSUS[n])

    def test_sizes(self):
        self.assertEqual(set(CATALOG), {20, *range(24, 241, 2)})
        for n in (16, 21, 22, 242):
            with self.assertRaises(ValueError):
                build(n)
        with self.assertRaises(ValueError):
            topology(52, [1]*12)

    def test_catalog(self):
        sizes = CATALOG if os.getenv("MP_FULL") else (20, 24, 36, 52, 60, 140, 180, 240)
        for n in sizes:
            for i, pent in enumerate(CATALOG[n], 1):
                with self.subTest(n=n, variant=i):
                    cage = build(n, i)
                    self.assertEqual(len(cage.edges), 3*n//2)
                    self.assertEqual(sorted(map(len, cage.faces)), [5]*12+[6]*(n//2-10))
                    self.assertTrue(np.all(np.isfinite(cage.xyz)))
                    self.assertEqual(cage.spiral, pent)
                    props = properties(cage)
                    families, rotations = symmetry_features(cage)
                    self.assertEqual(sum(map(len, set(families))), len(cage.faces))
                    self.assertTrue(all(i in family for i, family in enumerate(families)))
                    proper = 1+sum((order-1)*len(axes) for order, axes in rotations.items())
                    self.assertIn(props["group_order"], (proper, 2*proper))
                    record = PREVIEWS[n][i]
                    self.assertEqual(props["point_group"], record["point_group"])
                    self.assertEqual(cage.contacts, record["pentagon_pairs"])
                    for key, value in record["initial"].items():
                        self.assertAlmostEqual(props["initial"][key], value, delta=.0001)
                    self.assertTrue(0 < props["initial"]["mesh_sphericity"] <= 1)
                    self.assertEqual(props["isolated_pentagon_rule"], cage.contacts == 0)
                    self.assertIn(props["group_order"], (1, 2, 3, 4, 6, 8, 10, 12, 20, 24, 60, 120))

    def test_coverage(self):
        groups = {n: representatives(n) for n in CATALOG}
        self.assertEqual(set().union(*groups.values()), set(GROUPS))
        self.assertEqual({n for n in groups if "Ih" in groups[n]}, {20, 60, 80, 180, 240})
        self.assertEqual({n for n in groups if "I" in groups[n]}, {140})
        self.assertEqual(set(groups[20]), {"Ih"})
        self.assertEqual(set(groups[24]), {"D6d"})
        self.assertIn("D6h", groups[36])
        self.assertIn("D3h", groups[36])
        self.assertIn("C2v", groups[36])
        self.assertEqual(len(groups[180]), 20)
        self.assertEqual(CENSUS[180]["Ih"], 1)
        self.assertEqual(CENSUS[180]["C1"], 79426654)
        self.assertEqual(sum(CENSUS[180].values()), 79538751)
        self.assertEqual(set(CENSUS), set(CATALOG))
        self.assertEqual(sum(sum(row.values()) for row in CENSUS.values()), 14206467600)
        for n in (60, 80, 140, 180, 240):
            c = build(n, default_variant(n))
            self.assertEqual(properties(c)["point_group"], "I" if n == 140 else "Ih")
        for n in CATALOG:
            self.assertEqual(set(groups[n]), {row["point_group"] for row in PREVIEWS[n].values()})
            self.assertEqual(list(groups[n]), list(CENSUS[n]))
            if not {"I", "Ih"} & groups[n].keys():
                def rank(i):
                    row = PREVIEWS[n][i]
                    return row["pentagon_pairs"], -row["initial"]["mesh_sphericity"], i
                self.assertEqual(default_variant(n), min(PREVIEWS[n], key=rank))

    def test_index(self):
        library = Library()
        for n in CENSUS if os.getenv("MP_FULL") else (30, 36, 60, 80, 100, 180, 240):
            for group, total in CENSUS[n].items():
                with self.subTest(n=n, group=group):
                    known = library.known(n, group)
                    self.assertEqual(len(known), len(library.loaded(n, group)))
                    self.assertLessEqual(len(known), total)
                    if group == "C1" and n > 80:
                        continue
                    codes = indexed(n, group)
                    self.assertEqual(codes.shape, (total, 12))
                    self.assertTrue(np.all(codes[:, 1:] > codes[:, :-1]))
                    self.assertTrue(codes.min() >= 1 and codes.max() <= n//2+2)
                    keys = codes.view("S12").ravel()
                    self.assertTrue(np.all(keys[:-1] < keys[1:]))
                    for code in known:
                        self.assertIn(code, keys)

    def test_exhaustion(self):
        library = Library()
        for n, group in [(30, "C2v"), (180, "Ih"), (180, "Td")]:
            with self.assertRaises(ValueError):
                library.another(n, group)
        for n, group in [(36, "C1"), (52, "D2d"), (180, "D5d")]:
            while len(library.loaded(n, group)) < CENSUS[n][group]:
                cage, props = library.another(n, group, seed=42)
                self.assertEqual(props["point_group"], group)
                self.assertEqual(len(library.known(n, group)), len(library.loaded(n, group)))
            with self.assertRaises(ValueError):
                library.another(n, group)

    def test_generated(self):
        with tempfile.TemporaryDirectory() as root:
            library = Library()
            for n, group in [(60, "C1"), (180, "C1"), (240, "C1"), (240, "C2")]:
                with self.subTest(n=n, group=group):
                    count = len(library.rows(n))
                    a, p = library.another(n, group, root, seed=17)
                    self.assertEqual(p["point_group"], group)
                    self.assertEqual(a.spiral, Library().another(n, group, seed=17)[0].spiral)
                    self.assertEqual(bytes(a.spiral), canonical(n, tuple(a.spiral)))
                    self.assertEqual(a.variant, count+1)
                    saved, = Path(root, "isomers").glob(f"MP{n}_{group}_*.json")
                    second, _ = library.another(n, group, seed=17)
                    self.assertNotEqual(a.spiral, second.spiral)
                    self.assertIs(library.restore(saved)[0], a)
                    self.assertEqual(Library().restore(saved)[0].edges, a.edges)
                    model = export(a, root)/"model.json"
                    metadata = json.loads(model.read_text())
                    self.assertEqual(metadata["possible_isomers"], CENSUS[n][group])
                    self.assertEqual(metadata["generation_seed"], 17)
                    self.assertEqual(Library().restore(model)[0].edges, a.edges)
                    metadata["point_group"] = "Ih"
                    saved.write_text(json.dumps(metadata))
                    with self.assertRaises(ValueError):
                        library.restore(saved)

    def test_symmetry(self):
        for n, i, name, order in [(20, 1, "Ih", 120), (24, 1, "D6d", 24),
                                  (26, 1, "D3h", 12), (28, 1, "Td", 24),
                                  (28, 2, "D2", 4), (36, 1, "C2v", 4),
                                  (36, 4, "Cs", 2), (60, 1, "Ih", 120), (60, 2, "C1", 1)]:
            with self.subTest(n=n, variant=i):
                cage = build(n, i)
                props = properties(cage)
                self.assertEqual((props["point_group"], props["group_order"]), (name, order))
                if n <= 36:
                    g = nx.Graph(cage.edges)
                    matcher = nx.algorithms.isomorphism.GraphMatcher(g, g)
                    ref = {tuple(p[j] for j in range(n)) for p in matcher.isomorphisms_iter()}
                    self.assertEqual(set(automorphisms(cage)), ref)
        self.assertEqual(build(20).contacts, 30)
        self.assertEqual(build(60, 2).contacts, 5)

    def test_elongated_cages(self):
        for n, group, spiral in [
                (236, "D3h", [1, 2, 3, 5, 7, 9, 112, 114, 116, 118, 119, 120]),
                (140, "Ci", [1, 2, 3, 5, 14, 31, 46, 57, 69, 70, 71, 72])]:
            cage = from_spiral(n, 0, spiral)
            self.assertEqual(properties(cage)["point_group"], group)
            distances = np.linalg.norm(cage.xyz[:, None] - cage.xyz[None, :], axis=2)
            i, j = np.array(cage.edges).T
            self.assertLess(distances[i, j].max(), 1.6)
            self.assertGreaterEqual(distances[i, j].min(), 1.1)
            distances[i, j] = distances[j, i] = np.inf
            np.fill_diagonal(distances, np.inf)
            self.assertGreaterEqual(distances.min(), 1.9)

    def test_geometry(self):
        cube = np.array([[-1,-1,-1], [1,-1,-1], [1,1,-1], [-1,1,-1],
                         [-1,-1,1], [1,-1,1], [1,1,1], [-1,1,1]])
        faces = [[3,2,1,0], [4,5,6,7], [0,1,5,4], [1,2,6,5], [2,3,7,6], [3,0,4,7]]
        mesh = Mesh(faces)
        result = mesh.measure(cube)
        self.assertAlmostEqual(result["volume_sigma3"], 8)
        self.assertAlmostEqual(result["area_sigma2"], 24)
        self.assertAlmostEqual(result["mesh_sphericity"], np.pi/6)
        self.assertAlmostEqual(result["asphericity"], 0)
        scaled = cube*[3, 2, 1]
        shape = mesh.measure(scaled)
        self.assertAlmostEqual(shape["Rg_sigma"], np.sqrt(14))
        self.assertAlmostEqual(shape["asphericity"], 6.5/14)
        self.assertAlmostEqual(shape["acylindricity"], 3/14)
        for i in [1, 2, 3]:
            self.assertAlmostEqual(shape[f"rms{i}_sigma"], 4-i)
        rotated = scaled @ np.array([[.6, .8, 0], [-.8, .6, 0], [0, 0, 1]]) + [8, 2, -4]
        flipped = Mesh([f[::-1] for f in faces]).measure(rotated)
        for k in shape:
            self.assertAlmostEqual(shape[k], flipped[k])
        with self.assertRaises(ValueError):
            mesh.measure(cube*0)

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
            props = json.loads((folder/"model.json").read_text())["particle_properties"]
            self.assertEqual(props["point_group"], "C1")
            self.assertEqual(props["pentagon_pairs"], 7)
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
                    shapes = np.genfromtxt(folder/"shape.csv", delimiter=",", names=True)
                    self.assertEqual(len(shapes), 101)
                    props = r["summary"]["particle_properties"]
                    self.assertAlmostEqual(props["mean"]["Rg_sigma"], r["summary"]["mean_rg"])
                    for key in props["initial"]:
                        self.assertAlmostEqual(props["mean"][key], shapes[key].mean())
                        self.assertAlmostEqual(props["sd_time"][key], shapes[key].std())
                    self.assertGreater(props["mean"]["asphericity"], 0)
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
            root.geometry("1000x660")
            for n in (180, 240, 140):
                app.n.set(n)
                app.update_variants()
                root.update()
                self.assertEqual(set(app.group_buttons), set(representatives(n)))
                self.assertIn("Full census", app.group_caption.cget("text"))
                self.assertEqual(app.generate_btn.cget("state"), "disabled")
                self.assertEqual(app.cage.variant, default_variant(n))
                self.assertGreater(app.view.winfo_height(), 180)
                for widget in (app.possible, app.generate_btn, app.info):
                    self.assertGreaterEqual(widget.winfo_width(), widget.winfo_reqwidth())
                for chip in app.group_buttons.values():
                    self.assertTrue(chip.winfo_ismapped())
                    self.assertGreaterEqual(chip.winfo_width(), chip.winfo_reqwidth())
                app.group_buttons["D2"].invoke()
                root.update()
                self.assertEqual(app.cage.variant, representatives(n)["D2"])
                self.assertEqual(app.panel.table.selection(), (str(app.cage.variant),))
                self.assertIn("D2 ", app.panel.group.cget("text"))
            app.n.set(180)
            app.update_variants()
            app.group_buttons["C1"].invoke()
            self.assertIn("79,426,654", app.possible.cget("text"))
            app.generate_btn.invoke()
            self.assertTrue(app.busy)
            self.assertEqual(app.generate_btn.cget("state"), "disabled")
            deadline = time.monotonic()+30
            while app.busy and time.monotonic() < deadline:
                root.update()
                time.sleep(.025)
            self.assertFalse(app.busy)
            generated = app.cage
            self.assertEqual(generated.variant, len(CATALOG[180])+1)
            self.assertEqual(app.current_group, "C1")
            self.assertIsNone(app.result)
            app.group_buttons["Ih"].invoke()
            app.select_isomer(generated.variant)
            self.assertIs(app.cage, generated)
            app.start(False)
            self.assertEqual(json.loads((app.folder/"model.json").read_text())["pentagon_indices"],
                             generated.spiral)
            app.n.set(36)
            app.update_variants()
            app.group_buttons["C1"].invoke()
            app.generate_btn.invoke()
            deadline = time.monotonic()+10
            while app.busy and time.monotonic() < deadline:
                root.update()
                time.sleep(.025)
            self.assertEqual(app.generate_btn.cget("text"), "All isomers loaded")
            self.assertEqual(app.generate_btn.cget("state"), "disabled")
            app.n.set(100)
            app.update_variants()
            self.assertEqual([i for i in app.panel.ranking if i<=4], [1, 2, 3, 4])
            app.panel.rank.current(1)
            app.panel.rank_rows()
            self.assertEqual([i for i in app.panel.ranking if i<=4], [1, 3, 2, 4])
            app.panel.rank.current(0)
            app.n.set(60)
            app.update_variants()
            self.assertIn("Full census", app.group_caption.cget("text"))
            self.assertEqual(app.cage.contacts, 0)
            self.assertEqual([i for i in app.panel.ranking if i<=4], [1, 3, 2, 4])
            self.assertIn("Ih", app.panel.group.cget("text"))
            app.axes_button.invoke()
            self.assertIn("no unique", app.legend.cget("text"))
            app.panel.rank.current(2)
            app.panel.rank_rows()
            self.assertEqual([i for i in app.panel.ranking if i<=4], [1, 2, 4, 3])
            root.update()
            app.panel.table.selection_set("2")
            root.update()
            self.assertEqual(app.cage.variant, 2)
            self.assertIn("C1", app.panel.group.cget("text"))
            self.assertIn("Principal axes", app.legend.cget("text"))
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
            app.tabs[0].invoke()
            self.assertIn("±", app.panel.cells["mesh_sphericity"][1].cget("text"))
            for w, h in [(1180, 730), (1000, 660)]:
                root.geometry(f"{w}x{h}")
                root.update()
                app.redraw()
                self.assertGreater(app.view.winfo_height(), 200)
                self.assertGreater(app.charts["msd"].winfo_width(), 220)
                for widget in (app.panel.frame, app.panel.table, app.inputs[-1]):
                    self.assertGreaterEqual(widget.winfo_height(), widget.winfo_reqheight())
                    self.assertGreaterEqual(widget.winfo_width(), widget.winfo_reqwidth())
                for widget in app.inputs:
                    self.assertTrue(widget.winfo_ismapped())
                print("GUI", w, h, app.view.winfo_width(), app.view.winfo_height(),
                      app.charts["msd"].winfo_width(), app.charts["msd"].winfo_height())


if __name__ == "__main__":
    unittest.main()
