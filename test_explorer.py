"""Property filters, exact face orbits, orientation and viewer integration."""
from pathlib import Path
import os
import tempfile
from threading import Event
import time
import unittest
from unittest.mock import patch

import numpy as np

from cage import CENSUS, build, default_variant, representatives
from explorer import Filters
from isomers import Library
from properties import radial_distances, symmetry_features
from render import VIEWS, particle


class ExplorerTests(unittest.TestCase):
    def test_filters(self):
        library = Library()
        self.assertEqual(len(Filters().previews(library)), 1495)
        query = Filters.parse("180", "Any", "0,90", "0.05", "0", "Yes")
        self.assertEqual([(i, row["point_group"]) for n, i, row in query.previews(library)],
                         [(21, "Ih"), (17, "D5")])
        self.assertEqual(Filters(group="Ih").available(library), [])
        self.assertEqual(len(Filters(group="Ih").previews(library)), 5)
        self.assertEqual(Filters(180, "Ih").available(library), [])
        for args in [("22", "Any", "", "", "", "Any"), ("180", "Td", "", "", "", "Any"),
                     ("All", "Any", "", "", "1", "Yes"), ("All", "Any", "", "", "0", "No"),
                     ("60", "Any", "nan", "", "", "Any"), ("60", "Ih", "", "-1", "", "Any"),
                     ("60", "Any", "", "", "1.5", "Any")]:
            with self.assertRaises(ValueError):
                Filters.parse(*args)

    def test_exploration(self):
        lib = Library()
        stop = Event()
        # The second D5d isomer exists. A rejected match never consumes a session ID.
        before = lib.rows(180)
        self.assertEqual(list(Filters(180, "D5d", psi=1.).explore(lib, 10, stop)), [None])
        self.assertEqual(before, lib.rows(180))
        with tempfile.TemporaryDirectory() as root:
            results = list(Filters(180, "D5d").explore(lib, 10, stop))
            self.assertEqual(len(results), 1)
            cage, p = lib.remember(*results[0], output=root)
            self.assertEqual(p["point_group"], "D5d")
            self.assertEqual(len(lib.known(180, "D5d")), 2)
            self.assertEqual(len(Filters().previews(lib)), 1496)
            saved, = Path(root, "isomers").glob("*.json")
            self.assertEqual(Library().restore(saved)[0].edges, cage.edges)
        self.assertFalse(Filters(180, "D5d").available(lib))
        chosen = []
        for item in Filters(52).explore(lib, 5, stop):
            if item:
                cage, props = lib.remember(*item)
                chosen.append(cage.variant)
        self.assertEqual(len(chosen), 5)
        self.assertEqual(len(set(chosen)), 5)
        stop.set()
        self.assertEqual(list(Filters(240, "C1").explore(lib, 10, stop)), [])

    def test_ideal_symmetry(self):
        for n, sizes in [(20, [12]), (60, [12, 20]), (180, [12, 20, 60]), (240, [12, 20, 30, 60])]:
            cage = build(n, default_variant(n))
            orbits, axes = symmetry_features(cage)
            self.assertEqual(sorted(len(o) for o in set(orbits)), sizes)
            self.assertEqual({k: len(v) for k, v in axes.items()}, {2: 15, 3: 10, 5: 6})
            for i, orbit in enumerate(orbits):
                self.assertIn(i, orbit)
                self.assertTrue(all(orbits[j] == orbit and len(cage.faces[i]) == len(cage.faces[j])
                                    for j in orbit))
        cage = build(180, representatives(180)["C1"])
        orbits, axes = symmetry_features(cage)
        self.assertEqual(len(set(orbits)), 92)
        self.assertFalse(axes)
        cs = build(52, representatives(52)["Cs"])
        self.assertFalse(symmetry_features(cs)[1])

    def test_color_maps(self):
        c = build(180, default_variant(180))
        r = radial_distances(c.xyz)
        self.assertAlmostEqual(r.std()/r.mean(), .03434554, places=5)
        np.testing.assert_allclose(r, radial_distances(c.xyz+[100, -42, 3]))
        sphere = build(60)
        self.assertLess(np.ptp(radial_distances(sphere.xyz)), 1e-8)
        views = [particle(c, mode=mode, size=(320, 300)).tobytes() for mode in VIEWS[:-1]]
        self.assertEqual(len(set(views)), len(views))
        self.assertEqual(particle(sphere, mode="Radial distance", axes=True).size, (720, 520))

    @unittest.skipUnless(os.getenv("MP_GUI"), "Optional window test")
    def test_explorer_gui(self):
        import tkinter as tk
        from studio import Studio
        root = tk.Tk()
        root.attributes("-alpha", 0)
        self.addCleanup(root.destroy)
        failures = []
        root.report_callback_exception = lambda *exc: failures.append(exc)
        app = Studio(root)
        self.addCleanup(app.pool.shutdown)
        finder = app.finder
        root.geometry("1000x660")
        app.n.set(180)
        app.update_variants()
        app.tabs[2].invoke()
        root.update()

        def apply(**values):
            for key, value in values.items():
                finder.values[key].set(value)
            finder.refresh()
            root.update()

        def wait_idle():
            until = time.monotonic()+15
            while app.busy and time.monotonic() < until:
                root.update()
                time.sleep(.015)
            root.update()
            self.assertFalse(app.busy)
            self.assertEqual(failures, [])

        apply(nodes="All")
        self.assertEqual(len(finder.table.get_children()), 1495)
        self.assertEqual(finder.search_btn["state"], "disabled")
        apply(nodes="180", ipr="Yes", psi=".90", asphericity=".05")
        self.assertEqual(finder.table.get_children(), ("180-21", "180-17"))
        for item in ["180-17", "180-21"]:
            finder.table.selection_set(item)
            root.update()
            self.assertEqual(app.cage.variant, int(item.split("-")[1]))
        for widget in [finder.table, finder.search_btn, app.mode, *app.tabs]:
            self.assertGreaterEqual(widget.winfo_width(), widget.winfo_reqwidth())
        for view in VIEWS:
            app.mode.set(view)
            app.change_view()
            root.update()
            self.assertEqual(app.legend.winfo_width(), app.legend.winfo_reqwidth())
        app.mode.set("Equivalent faces")
        app.change_view()
        root.update()
        for size in (12, 20, 60):
            ids = np.asarray(app.hit_map)[::2, ::2].astype(int)-1
            targets = [i for i, f in enumerate(app.features[0]) if len(f) == size]
            y, x = np.argwhere(np.isin(ids, targets))[0]
            for event in ("<ButtonPress-1>", "<ButtonRelease-1>"):
                app.view.event_generate(event, x=int(x), y=int(y))
            root.update()
            self.assertIn(app.selected_face, targets)
            self.assertIn(f"{size} of", app.legend["text"])
        app.mode.set("Symmetry axes")
        app.change_view()
        self.assertIn("5-fold", app.legend["text"])
        app.view.event_generate("<ButtonPress-1>", x=90, y=90)
        app.view.event_generate("<ButtonRelease-1>", x=90, y=90)
        self.assertIn("3-fold", app.legend["text"])
        with tempfile.TemporaryDirectory() as folder, patch("studio.simulate", side_effect=AssertionError):
            app.path = Path(folder)
            finder.reset()
            apply(group="D5d")
            finder.search_btn.invoke()
            wait_idle()
            self.assertEqual((finder.checked, finder.found), (1, 1))
            self.assertEqual(len(finder.table.get_children()), CENSUS[180]["D5d"])
            self.assertEqual(finder.search_btn["state"], "disabled")
            finder.table.selection_set(finder.table.get_children()[0])
            root.update()
            self.assertEqual(app.current_group, "D5d")
            self.assertEqual(app.cage.variant, 23)
            apply(nodes="52", group="C1")
            finder.limit.set(5)
            finder.search_btn.invoke()
            wait_idle()
            self.assertEqual((finder.checked, finder.found), (5, 5))
            self.assertEqual(len(list(app.path.glob("isomers/*.json"))), 6)
            apply(nodes="240", group="C1")
            finder.search_btn.invoke()
            finder.search_btn.invoke()
            wait_idle()
            self.assertEqual(finder.found, 0)
            self.assertIn("Stopped", finder.note["text"])
            self.assertFalse(list(app.path.rglob("run.in")))
        self.assertEqual(failures, [])
