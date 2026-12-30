"""Cross-check radiation, 3D heat flow and equilibrium in one synthetic example."""

import json
import unittest

import heated_part
import holdmydewar as hmd


def loaded(floating=False):
    m = json.loads((hmd.ROOT / "examples/bar.json").read_text())
    m["ports"] = m["ports"][:1]
    # Deliberately inconsistent winding on each end.
    m["patches"] = [dict(kind="surface", node="warm", triangles=[[1, 3, 7], [1, 5, 7]])]
    if floating:
        m["ports"] = []
        m["patches"].insert(
            0, dict(kind="surface", node="cold", triangles=[[0, 2, 6], [0, 4, 6]])
        )
    return m


class ThermalFieldTests(unittest.TestCase):
    def test_solved_field_and_direct_input(self):
        for mode in ("mixed", "floating", "isothermal"):
            m = loaded(mode == "floating")
            if mode == "isothermal":
                m["ports"].append(dict(node="warm", vertices=[1, 3, 5, 7]))
                m["patches"] = []
            net = dict(
                nodes=[
                    dict(name="cold", fixed_k=4),
                    dict(name="warm", initial_k=10, power_w=4),
                ],
                solids=[hmd.reduce_mesh(m)["solid"]],
            )
            s = hmd.solve(net)
            self.assertAlmostEqual(s["nodes"]["warm"]["temperature_k"], 44)
            result = hmd.field_from_solution(m, s)
            by_t = hmd.field(m, {"cold": 4, "warm": 44})
            by_q = (
                hmd.field(m, {"cold": 4}, patch_w={"warm": 4}) if m["patches"] else by_t
            )
            for r in (result, by_q, by_t):
                self.assertAlmostEqual(r["port_heat_w"]["cold"], -4)
                self.assertAlmostEqual(r["port_heat_w"]["warm"], 4)
                for x, t in zip(m["vertices_m"], r["temperature_k"], strict=True):
                    self.assertAlmostEqual(t, 4 + 400 * x[0])
            m["material"]["k_w_mk"] *= 2
            with self.assertRaisesRegex(hmd.ModelError, "mismatch"):
                hmd.field_from_solution(m, s)
            s["links"]["bar[0]"]["from"] = "other"
            with self.assertRaisesRegex(hmd.ModelError, "order"):
                hmd.field_from_solution(m, s)

    def test_outward_normals_from_tetrahedra(self):
        m = loaded(True)
        surfaces = hmd.surface_geometries(m)
        self.assertEqual(set(surfaces), {"cold", "warm"})
        for name, sign in (("cold", -1), ("warm", 1)):
            g = surfaces[name]
            self.assertEqual(g["kind"], "triangles")
            for a, b, c in g["vertices_m"]:
                nx = (b[1] - a[1]) * (c[2] - a[2]) - (c[1] - a[1]) * (b[2] - a[2])
                self.assertGreater(sign * nx, 0)
        m["patches"][0]["triangles"] = [[0, 1, 7]]
        with self.assertRaisesRegex(hmd.ModelError, "exterior"):
            hmd.surface_geometries(m)

    def test_radiative_face_and_uniform_volume_load(self):
        errors = []
        for n in (1, 2):
            solved, mesh, field, optics = heated_part.run(rays=16384, refinement=n)
            heads = solved["nodes"]
            flows = field["port_heat_w"]
            self.assertAlmostEqual(optics["area_m2"], 0.001)
            self.assertAlmostEqual(flows["body"], 0.01)
            self.assertAlmostEqual(-flows["plate"], flows["body"] + flows["face"])
            self.assertAlmostEqual(
                heads["second"]["removed_w"], solved["links"]["cold link"]["heat_w"]
            )
            self.assertLess(solved["max_residual_w"], 1e-10)
            self.assertAlmostEqual(
                field["volume_mean_k"], field["patch_mean_k"]["body"]
            )
            # The black panel separates two black reservoirs. Radiation
            # into the face uses the solved shield temperature and face T.
            view = optics["sources"]["ambient"]["view_factor"]
            self.assertGreater(view, 0.015)
            self.assertLess(view, 0.026)
            face = heads["face"]["temperature_k"]
            ir = (
                0.18
                * 0.001
                * 5.670374419e-8
                * (
                    view * 295**4
                    + (1 - view) * heads["shield"]["temperature_k"] ** 4
                    - face**4
                )
            )
            self.assertAlmostEqual(ir, flows["face"], places=10)
            # k=0.4T so U=0.2T². Exact 1D profile under uniform generation.
            # End mean U is exact even for P1, volume mean converges as h².
            u0 = 0.2 * heads["plate"]["temperature_k"] ** 2
            self.assertAlmostEqual(0.2 * face**2, u0 + 100 * (ir + 0.01 / 2), places=8)
            bulk = u0 + 100 * (ir / 2 + 0.01 / 3)
            errors.append(abs(0.2 * field["patch_k"]["body"] ** 2 - bulk))
            self.assertLess(abs(max(field["temperature_k"]) - face), 0.002)
            self.assertEqual(len(field["temperature_k"]), len(mesh["vertices_m"]))
        self.assertLess(errors[1], errors[0] * 0.27)


if __name__ == "__main__":
    unittest.main()
