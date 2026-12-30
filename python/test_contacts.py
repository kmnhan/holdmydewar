"""End-to-end checks through the same CLI used by design studies."""

import json
import math
import unittest
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory

import contact_strip
import holdmydewar as hmd


def slab():
    return json.loads((hmd.ROOT / "examples/contacts.json").read_text())


class ContactTests(unittest.TestCase):
    def test_strip_recovers_the_design_choice(self):
        # Finite-thickness separation of variables, evaluated independently
        # in scripts/check_contacts.py. These are not prior solver results.
        results = []
        for length, exact in [(0.05, 4.172127127084945), (0.10, 4.158708164454194)]:
            r = hmd.contacts(contact_strip.strip(length))
            t = r["solution"]["nodes"]["heater"]["temperature_k"]
            results.append(t)
            self.assertAlmostEqual(t, exact, delta=5e-5)
            self.assertGreater(r["parts"]["strip"]["minimum_k"], 4.0)
            self.assertEqual(r["levels"][-1]["refinement"], "uniform")
            self.assertEqual(r["levels"][-1]["consecutive_passes"], 2)
            self.assertTrue(r["converged"])
            for level in r["levels"]:
                self.assertAlmostEqual(
                    level["contact_heat_w"]["joint"], 0.01, delta=1e-9
                )
                self.assertLess(level["field_residual_w"], 1.1e-10)
        self.assertAlmostEqual(results[0] - results[1], 0.01341896, delta=5e-5)

    def test_uniform_confirmation_catches_stagnation_in_the_contact_layer(self):
        m = contact_strip.strip()
        m["options"] = dict(temperature_tolerance_k=0.00015, max_levels=4)
        with self.assertRaises(hmd.ContactConvergenceError) as failure:
            hmd.contacts(m)
        r = failure.exception.report
        self.assertFalse(r["converged"])
        self.assertEqual(r["stop_reason"], "max_levels")
        first, second = r["levels"][-2:]
        self.assertEqual(first["consecutive_passes"], 1)
        self.assertEqual(second["refinement"], "uniform")
        self.assertGreater(second["change"]["temperature_k"], 0.00015)
        self.assertEqual(second["consecutive_passes"], 0)

    def test_balanced_watts_alone_do_not_pass_the_flux_test(self):
        m = contact_strip.strip()
        m["options"] = dict(
            temperature_tolerance_k=1,
            heat_tolerance_w=1e-7,
            relative_heat_tolerance=0,
            max_levels=2,
            required_passes=1,
        )
        r = hmd.contacts(m, require_converged=False)
        self.assertFalse(r["converged"])
        change = r["levels"][-1]["change"]
        self.assertLess(change["heat_w"], 1e-9)
        self.assertGreater(change["redistributed_w"], 1e-6)
        self.assertGreater(change["heat_ratio"], 1)
        self.assertEqual(change["limiting_heat"]["name"], "joint")
        self.assertEqual(change["limiting_heat"]["quantity"], "redistribution")
        self.assertEqual(change["temperature_at"]["kind"], "vertex")
        self.assertEqual(change["temperature_at"]["mesh"], "strip")
        self.assertEqual(len(change["temperature_at"]["position_m"]), 3)

    def test_thermal_map_with_radiation_and_a_free_joint(self):
        m = slab()
        # Construct an exact operating point. Stage 1 sees 3 W and stage 2
        # removes 0.4 W supplied through a surface joint. The hot end is
        # 6 K higher than the stage. Radiation supplies half the heater load.
        stage = 2.0 + 0.1 * 3 + 2 * 0.4
        t = stage + 6.0
        m["network"] = dict(
            nodes=[
                dict(name="first", power_w=3.0),
                dict(name="bath"),
                dict(name="wall", fixed_k=300),
                dict(name="heater", initial_k=15.0, power_w=0.2),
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
            links=[
                {
                    "name": "window",
                    "from": "wall",
                    "to": "heater",
                    "law": dict(
                        kind="effective_radiation",
                        exchange_area_m2=0.2 / (5.670374419e-8 * (300**4 - t**4)),
                    ),
                }
            ],
        )
        before = deepcopy(m)
        r = hmd.contacts(m)
        self.assertEqual(before, m)
        sol = r["solution"]
        for name, expect in [("first", 36.4), ("bath", stage), ("heater", t)]:
            self.assertAlmostEqual(
                sol["nodes"][name]["temperature_k"], expect, delta=1e-8
            )
        self.assertAlmostEqual(sol["nodes"]["bath"]["removed_w"], 0.4, delta=1e-10)
        self.assertAlmostEqual(r["contacts"]["joint"]["heat_w"], 0.4, delta=1e-9)

    def test_mesh_after_a_budget_stop_is_the_last_completed_level(self):
        case = slab()
        case["options"].update(max_tetrahedra=49, include_fields=True)
        r = hmd.contacts(case, require_converged=False)
        self.assertEqual(r["stop_reason"], "max_tetrahedra")
        self.assertEqual(r["levels"][-1]["tetrahedra"], 48)
        f = r["fields"]["bar"]
        self.assertEqual(len(f["mesh"]["tetrahedra"]), 48)
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "slab.vtk"
            hmd.write_vtk(path, f["mesh"], f)
            self.assertIn("CELL_DATA 48", path.read_text())
        self.assertAlmostEqual(r["parts"]["bar"]["volume_m3"], 1e-4)
        self.assertEqual(r["parts"]["bar"]["minimum_at_m"][0], 0.0)
        self.assertEqual(r["parts"]["bar"]["maximum_at_m"][0], 0.1)

    def test_contact_geometry_is_rotation_and_numbering_independent(self):
        # Unequal contact grids. Tilt both parts together and reindex the
        # bottom solid, preserving its connectivity and physical position.
        case = contact_strip.strip(h=50, grid=(20, 2, 1))
        bottom = contact_strip.strip(grid=(18, 3, 1))["meshes"][0]
        bottom["name"] = "return"
        bottom["ports"][0]["node"] = "bath"
        bottom["vertices_m"].reverse()
        for v in bottom["vertices_m"]:
            v[2] *= -1

        def flip(indices):
            return [len(bottom["vertices_m"]) - 1 - i for i in indices]

        port = bottom["ports"][0]
        port["vertices"] = flip(port["vertices"])
        bottom["tetrahedra"] = [flip(t) for t in bottom["tetrahedra"]]
        patch = bottom["patches"][0]
        patch["triangles"] = [flip(t) for t in reversed(patch["triangles"])]
        case["contacts"][0]["to"] = dict(mesh="return", patch="underside")
        case["meshes"].append(bottom)
        for mesh in case["meshes"]:
            for v in mesh["vertices_m"]:
                x, y, z = v
                v[:] = [0.8 * x + 0.6 * z + 0.3, y - 0.4, 0.8 * z - 0.6 * x + 0.2]
        report = hmd.contacts(case)
        self.assertAlmostEqual(
            report["contacts"]["joint"]["area_m2"], 0.002, delta=1e-12
        )
        heater = report["solution"]["nodes"]["heater"]["temperature_k"]
        self.assertTrue(math.isclose(heater, 4.317416328908388, abs_tol=1e-4))


if __name__ == "__main__":
    unittest.main()
