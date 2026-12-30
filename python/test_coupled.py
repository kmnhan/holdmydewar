"""Integration checks on public CLI inputs, concentration and energy accounting."""

import json
import unittest
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory

import holdmydewar as hmd
import radiation_strip


def free_bar():
    return json.loads((hmd.ROOT / "examples/contacts.json").read_text())


def illuminated_bar():
    m = free_bar()
    m["meshes"][0]["ports"] = []
    m["meshes"][0]["patches"].append(
        dict(kind="surface", node="exposed", triangles=[[1, 3, 7], [5, 7, 1]])
    )
    m["network"] = dict(
        nodes=[dict(name="bath", fixed_k=4), dict(name="room", fixed_k=300)]
    )
    m["radiation"] = dict(
        environment=dict(node="room"),
        surfaces=[dict(mesh="bar", patch="exposed", emissivity=0.1)],
    )
    m["options"]["include_fields"] = True
    return m


class CoupledTests(unittest.TestCase):
    def test_radiation_drives_a_known_two_stage_operating_point(self):
        m = illuminated_bar()
        m["network"] = dict(
            nodes=[
                dict(name="first", power_w=3),
                dict(name="bath"),
                dict(name="room", fixed_k=300),
            ],
            load_maps=[
                hmd.load_map(
                    ["first", "bath"],
                    [
                        (a, b, 30 + 2 * a + b, 2 + 0.1 * a + 2 * b)
                        for a in (0, 10)
                        for b in (0, 1)
                    ],
                )
            ],
        )
        # Choose ε so the 10 K/W bar and 5 K/W joint carry exactly
        # 0.4 W to the second stage. No prescribed power on the bar.
        eta = 0.4 / (0.001 * 5.670374419e-8 * (300**4 - 9.1**4))
        m["radiation"]["surfaces"][0]["emissivity"] = eta
        before = deepcopy(m)
        r = hmd.coupled(m)
        self.assertEqual(before, m)
        nodes = r["solution"]["nodes"]
        for name, t, q in [("first", 36.4, 3.0), ("bath", 3.1, 0.4)]:
            self.assertAlmostEqual(nodes[name]["temperature_k"], t, delta=1e-7)
            self.assertAlmostEqual(nodes[name]["removed_w"], q, delta=1e-8)
        self.assertAlmostEqual(r["contacts"]["joint"]["heat_w"], 0.4, delta=1e-8)
        self.assertAlmostEqual(r["parts"]["bar"]["maximum_k"], 9.1, delta=1e-7)
        surface = r["radiation"]["surfaces"]["bar.exposed"]
        self.assertAlmostEqual(surface["net_w"], 0.4, delta=1e-8)
        self.assertAlmostEqual(
            r["radiation"]["terminal_heat_w"]["room"], -0.4, delta=1e-8
        )
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "exposed.vtk"
            hmd.write_radiation_vtk(path, r, "bar", "exposed")
            data = path.read_text().splitlines()
            self.assertIn(f"CELL_DATA {surface['triangles']}", data)
            flux = [float(x) for x in data[-surface["triangles"] :]]
            for q in flux:
                self.assertAlmostEqual(q, 400, delta=1e-5)
            with self.assertRaises(ValueError):
                hmd.write_radiation_vtk(path, r, "bar", "base")

    def test_sample_uncertainty_propagates_to_both_cooler_stages(self):
        # The two-stage example has a load map with known linear slopes.
        # Screen the emitting end to make its incident power fluctuate.
        m = json.loads((hmd.ROOT / "examples/coupled.json").read_text())
        m["network"]["nodes"].append(dict(name="mask", fixed_k=40))
        m["radiation"]["reservoirs"] = [
            dict(
                node="mask",
                geometry=dict(
                    kind="panel",
                    center_m=[0.12, 0.01, 0.025],
                    normal=[-1, 0, 0],
                    x_axis=[0, 1, 0],
                    holes=[
                        dict(shape=dict(kind="rectangle", width_m=0.01, height_m=0.02))
                    ],
                ),
            )
        ]
        m["options"].update(
            temperature_tolerance_k=0.1,
            heat_tolerance_w=1e-4,
            required_passes=1,
            include_fields=True,
        )
        m["radiation"]["sampling"] = dict(
            method="rays",
            seed=104,
            rays=8192,
            max_rays=8192,
            temperature_se_k=0.05,
            heat_se_w=1e-4,
        )
        r = hmd.coupled(m)
        d = r["radiation"]["sampling"]
        self.assertEqual(d["validation_solves"], 8)
        self.assertTrue(d["stratified_window"])
        q = d["surface_heat_se_w"]["bar.exposed"]
        self.assertGreater(q, 1e-7)
        self.assertAlmostEqual(d["node_load_se_w"]["bath"], q, delta=1e-8)
        self.assertAlmostEqual(d["node_removed_se_w"]["bath"], q, delta=1e-8)
        self.assertAlmostEqual(d["contact_heat_se_w"]["joint"], q, delta=1e-8)
        self.assertAlmostEqual(d["node_temperature_se_k"]["first"], q, delta=1e-8)
        self.assertAlmostEqual(d["node_temperature_se_k"]["bath"], 2 * q, delta=1e-8)
        self.assertAlmostEqual(d["node_load_se_w"]["first"], 0, delta=1e-10)
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "sampling.vtk"
            hmd.write_radiation_vtk(path, r, "bar", "exposed")
            data = path.read_text().splitlines()
            faces = r["fields"]["bar"]["mesh"]["patches"][1]["triangles"]
            ids = sorted({v for tri in faces for v in tri})
            for key in ("se_k", "bias_k"):
                start = data.index(f"SCALARS temperature_{key} double 1") + 2
                self.assertEqual(
                    list(map(float, data[start : start + len(ids)])),
                    [d[f"field_{key}"]["bar"][i] for i in ids],
                )

    def test_moving_opening_keeps_power_and_moves_the_heating_centroid(self):
        for x, expected, center in [
            (0.01, 4.09933239, 0.010740996),
            (0.09, 4.47536935, 0.089259004),
        ]:
            m = radiation_strip.study(x)
            m["options"].update(required_passes=1, temperature_tolerance_k=0.005)
            r = hmd.coupled(m)
            self.assertAlmostEqual(
                radiation_strip.tip(r["fields"]["strip"]), expected, delta=1e-6
            )
            s = r["radiation"]["surfaces"]["strip.exposed"]
            self.assertAlmostEqual(s["net_w"], 0.00957836221, delta=1e-8)
            self.assertAlmostEqual(s["heating_centroid_m"][0], center, delta=1e-8)
            self.assertEqual(r["radiation"]["sampling"]["histories"], 0)

    def test_cached_samples_are_rebound_for_each_case(self):
        m = illuminated_bar()
        m["options"].update(temperature_tolerance_k=0.5, heat_tolerance_w=1e-3)
        m["radiation"]["sampling"] = dict(
            method="rays",
            rays=16384,
            max_rays=16384,
            temperature_se_k=0.5,
            heat_se_w=1e-3,
            batches=4,
        )
        n = deepcopy(m["network"])
        n["nodes"][1]["fixed_k"] = 250
        cases = [
            {},
            dict(network=n),
            dict(materials=dict(bar=dict(kind="constant", k_w_mk=20))),
            {},
        ]
        rows = hmd.coupled_batch(m, cases)
        for i, r in enumerate(rows):
            d = r["radiation"]["sampling"]
            self.assertEqual(d["reused_histories"], d["total_histories"] if i else 0)
            self.assertEqual(d["validation_solves"], 4)
            self.assertIn("bar.exposed", d["surface_heat_se_w"])
        self.assertEqual(rows[0]["parts"], rows[3]["parts"])
        self.assertEqual(rows[0]["fields"], rows[3]["fields"])
        self.assertLess(
            rows[1]["parts"]["bar"]["maximum_k"], rows[0]["parts"]["bar"]["maximum_k"]
        )
        self.assertLess(
            rows[2]["parts"]["bar"]["maximum_k"], rows[0]["parts"]["bar"]["maximum_k"]
        )
        self.assertEqual(hmd.coupled(dict(m, network=n))["parts"], rows[1]["parts"])
        n["nodes"][1] = dict(name="room", initial_k=300)
        with self.assertRaisesRegex(hmd.ModelError, "fixed_k"):
            hmd.coupled_batch(m, [dict(network=n)])

    def test_unfinished_cases_remain_inspectable(self):
        m = illuminated_bar()
        m["options"]["max_levels"] = 1
        with self.assertRaises(hmd.CoupledConvergenceError) as failure:
            hmd.coupled(m)
        self.assertEqual(failure.exception.report["stop_reason"], "max_levels")
        self.assertEqual(failure.exception.index, 0)
        self.assertEqual(failure.exception.reports, [failure.exception.report])
        with self.assertRaises(hmd.CoupledConvergenceError) as failure:
            hmd.coupled_batch(m, [{}, {}])
        self.assertEqual(failure.exception.index, 0)
        self.assertEqual(len(failure.exception.reports), 2)
        self.assertFalse(hmd.coupled(m, require_converged=False)["converged"])


if __name__ == "__main__":
    unittest.main()
