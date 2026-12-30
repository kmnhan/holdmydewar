"""Check heat loads, convergence and error reporting in the Python interface."""

import json
import math
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import coatings
import holdmydewar as hmd
import shield_span


def example(filename):
    return json.loads((hmd.ROOT / "examples" / filename).read_text(encoding="utf-8"))


class WrapperTests(unittest.TestCase):
    def test_missing_solver_override_does_not_silently_select_another_build(self):
        with tempfile.TemporaryDirectory() as tmp:
            missing = Path(tmp) / "missing executable"
            with (
                patch.dict(os.environ, {"HOLDMYDEWAR_BIN": str(missing)}),
                self.assertRaisesRegex(FileNotFoundError, "HOLDMYDEWAR_BIN"),
            ):
                hmd.solve(example("conduction.json"))

    def test_coupled_coatings_budget(self):
        rows = coatings.study(8192)
        self.assertEqual(len(rows), 12)
        for r in rows:
            q = r["conduction_w"] + r["radiation_w"]
            self.assertAlmostEqual(r["second_w"], 0.05 + q, places=9)
            self.assertAlmostEqual(
                r["mass_k"] - r["second_k"], q / r["mount_w_per_k"], places=8
            )
            self.assertAlmostEqual(
                r["first_w"] - 1.0, r["screen_k"] - r["first_k"], places=9
            )
            self.assertLess(abs(r["imbalance_w"]), 1.0e-9)
        self.assertLess(rows[0]["radiation_w"], rows[4]["radiation_w"])
        self.assertLess(rows[1]["mass_k"], rows[0]["mass_k"])

    def test_distributed_load_between_two_coolers(self):
        # In thermal potential U = integral(k dT), U'' = -flux/thickness.
        # Check every station, including end control volumes, at variable k.
        length, count, thickness, flux, perimeter = 10.0, 20, 0.003, 3.0, 1.25
        model = shield_span.build(
            length,
            count,
            thickness_m=thickness,
            flux_w_m2=flux,
            perimeter_m=perimeter,
            uniform=True,
        )
        solved = hmd.solve(model)
        nodes = [solved["nodes"][str(i)] for i in range(count + 1)]
        for sink in (nodes[0], nodes[-1]):
            self.assertAlmostEqual(
                sink["load_w"], flux * perimeter * length / 2, places=9
            )
        temps = [n["temperature_k"] for n in nodes]
        curve = hmd.material({"kind": "ofhc", "rrr": 150}, temps, reference_k=45.0)
        for i, p in enumerate(curve):
            x = length * i / count
            self.assertAlmostEqual(
                p["integral_w_m"], flux * x * (length - x) / (2 * thickness), places=6
            )
        with self.assertRaises(hmd.ModelError):
            hmd.material({"kind": "ofhc", "rrr": 150}, temps, reference_k=1.0)

    def test_shield_refinement(self):
        for length in (10.0, 15.0):
            mesh = (16, 32, 64)
            runs = hmd.batch([shield_span.build(length, n) for n in mesh])
            peaks = [
                run["nodes"][str(n // 2)]["temperature_k"]
                for run, n in zip(runs, mesh, strict=True)
            ]
            self.assertLess(
                abs(peaks[-1] - peaks[-2]), 0.35 * abs(peaks[-2] - peaks[-3])
            )
            self.assertLess(abs(peaks[-1] - peaks[-2]), 0.001)
            for run, n in zip(runs, mesh, strict=True):
                self.assertAlmostEqual(
                    run["nodes"]["0"]["load_w"], run["nodes"][str(n)]["load_w"]
                )
                self.assertLess(abs(run["imbalance_w"]), 1.0e-9)
                self.assertLess(run["nodes"]["0"]["load_w"], 3.0 * length / 2)
                self.assertGreater(run["nodes"]["0"]["load_w"], 2.9 * length / 2)

    def test_batch_and_errors(self):
        models = [example("enclosure.json"), example("cryostat.json")]
        self.assertEqual(hmd.batch(models), [hmd.solve(m) for m in models])
        with self.assertRaisesRegex(hmd.ModelError, "case 1"):
            hmd.batch([models[0], {"nodes": []}])
        with self.assertRaises(ValueError):
            hmd.solve({"nodes": [{"name": "bad", "fixed_k": float("nan")}]})

    def test_transient_and_mesh(self):
        spec = example("cooldown.json")
        states = hmd.transient(**spec, tolerance_w=1e-10)
        self.assertEqual(len(states), spec["steps"])
        self.assertLess(
            states[-1]["nodes"]["block"]["temperature_k"],
            states[0]["nodes"]["block"]["temperature_k"],
        )
        bar = hmd.reduce_mesh(example("bar.json"))
        self.assertAlmostEqual(bar["solid"]["shape_m"][0][0], 0.01)

    def test_two_sided_screen_at_equilibrium(self):
        scene = example("shells.json")
        scene["rays"] = 8192
        result = hmd.exchange(scene)
        self.assertEqual(result["histories"], 4 * scene["rays"])

        # Use the same exchange areas at different temperatures. The screen
        # must float to the weighted average in T^4 with no conduction.
        def area(name):
            return next(
                p["exchange_area_m2"]
                for p in result["pairs"]
                if {p["from"], p["to"]} == {"screen", name}
            )

        warm, cold = area("ambient"), area("mass")
        model = {
            "nodes": [
                {"name": "screen", "initial_k": 80.0},
                {"name": "mass", "fixed_k": 5.0},
                {"name": "ambient", "fixed_k": 250.0},
            ],
            "links": result["links"],
        }
        expected = ((warm * 250**4 + cold * 5**4) / (warm + cold)) ** 0.25
        s = hmd.solve(model)
        self.assertAlmostEqual(s["nodes"]["screen"]["temperature_k"], expected)
        self.assertAlmostEqual(
            s["nodes"]["ambient"]["load_w"], -s["nodes"]["mass"]["load_w"]
        )

    def test_field_and_vtk(self):
        mesh = example("bar.json")
        result = hmd.field(mesh, {"cold": 4.0, "warm": 44.0})
        self.assertAlmostEqual(result["volume_mean_k"], 24.0)
        self.assertAlmostEqual(result["port_heat_w"]["warm"], 4.0)
        with tempfile.TemporaryDirectory() as folder:
            out = Path(folder) / "bar.vtk"
            hmd.write_vtk(out, mesh, result)
            text = out.read_text(encoding="ascii")
            self.assertIn("POINTS 8 double", text)
            self.assertIn("CELLS 6 30", text)
            self.assertIn("CELL_DATA 6", text)
            self.assertIn("VECTORS heat_flux_w_m2 double", text)
            with self.assertRaises(ValueError):
                hmd.write_vtk(out, mesh, dict(result, temperature_k=[]))

    def test_pinhole_and_unobserved_heat(self):
        scene = example("pinhole.json")
        guided = hmd.trace(scene)
        expected = 5.396425372384992e-9
        self.assertAlmostEqual(guided["net_absorbed_w"], expected, delta=1e-15)
        self.assertEqual(guided["sources"]["room"]["positive_histories"], 100_000)
        self.assertEqual(guided["unseen_net_upper_95_w"], 0)
        scene["aperture_sampling"] = {"max_guided_legs": 0}
        plain = hmd.trace(scene)
        self.assertEqual(plain["sources"]["room"]["positive_histories"], 0)
        self.assertGreater(plain["unseen_net_upper_95_w"], expected)
        self.assertEqual(plain["unresolved_net_bound_w"], 0)

    def test_inspect_implicit_and_explicit_windows(self):
        scene = example("pinhole.json")
        scene["probe"]["shape"] = dict(
            kind="annulus", inner_radius_m=0.0001, outer_radius_m=0.001
        )
        tube = dict(
            kind="cylinder",
            radius_m=0.015,
            length_m=0.2,
            center_m=[0, 0, 0.2],
            axis=[0, 0, 1],
        )
        scene["surfaces"].append(dict(scene["surfaces"][0], geometry=tube))
        windows = hmd.sampling_windows(scene)
        self.assertEqual(
            [w["kind"] for w in windows],
            ["annulus_center", "panel_hole", "tube_end", "tube_end"],
        )
        self.assertIsNone(windows[0]["surface_index"])
        self.assertEqual(windows[0]["node"], "sensor")
        self.assertEqual(windows[2]["surface_index"], 1)
        self.assertAlmostEqual(windows[2]["area_m2"], math.pi * 0.015**2)
        self.assertEqual(hmd.sampling_windows(example("shells.json")), [])

    def test_pinhole_drives_a_floating_sensor_to_the_known_temperature(self):
        # Choose a weak thermal link whose conduction at 5 K balances the
        # exact aperture heat and cooling to the rest of the 4 K screen.
        scene = example("pinhole.json")
        area = math.pi * 1e-6
        b = 2 + 500**2
        factor = 2 / (b + math.sqrt(b**2 - 4))
        net_at_five = 5.670374419e-8 * area * (factor * (295**4 - 4**4) + 4**4 - 5**4)
        support = {
            "name": "support",
            "from": "sensor",
            "to": "screen",
            "law": {"kind": "conductance", "w_per_k": net_at_five / (5 - 4)},
        }
        model = {
            "nodes": [
                {"name": "room", "fixed_k": 295},
                {"name": "screen", "fixed_k": 4},
                {"name": "sensor", "initial_k": 7},
            ],
            "links": [support, *hmd.trace(scene)["links"]],
        }
        result = hmd.solve(model)
        self.assertAlmostEqual(
            result["nodes"]["sensor"]["temperature_k"], 5, delta=1e-6
        )
        self.assertAlmostEqual(
            result["links"]["support"]["heat_w"], net_at_five, delta=1e-14
        )

    def test_optical_signs(self):
        scene = example("spheres.json")
        scene["rays"] = 4096
        r = hmd.trace(scene)
        self.assertGreater(r["net_absorbed_w"], 0)
        self.assertEqual(r["net_absorbed_w"], r["sources"]["shield"]["net_to_probe_w"])
        net = {
            "nodes": [
                {"name": "shield", "fixed_k": 80},
                {"name": "cold mass", "fixed_k": 4},
            ],
            "links": r["links"],
        }
        self.assertAlmostEqual(
            hmd.solve(net)["nodes"]["cold mass"]["load_w"], r["net_absorbed_w"]
        )


if __name__ == "__main__":
    unittest.main()
