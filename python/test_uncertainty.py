"""Independent checks for sampled thermal models and the command interface."""

import json
import math
import statistics
import tempfile
import unittest
from pathlib import Path

import holdmydewar as hmd
from temperature_limits import study as cooler_study


def example(name):
    return json.loads((hmd.ROOT / f"examples/{name}.json").read_text())


def ensemble(command, model, path, outputs, values, **parameter):
    config = dict(
        model={command: model},
        parameters=[
            dict(
                name="x",
                path=path,
                distribution={"kind": "discrete", "values": values},
                **parameter,
            )
        ],
        outputs=[dict(name=k, path=p) for k, p in outputs.items()],
        samples=len(values),
        seed=19,
        include_samples=True,
    )
    return hmd.uncertainty(config)


class UncertaintyTests(unittest.TestCase):
    def rows(self, report):
        self.assertIn("outputs", report["nominal"], report["nominal"])
        self.assertEqual(report["failed"], 0, report["failures"])
        return [(r["inputs"]["x"], r["outputs"]) for r in report["cases"]]

    def test_projected_transient_equals_backward_euler_solution(self):
        network = example("uncertainty")["model"]["solve"]
        network["nodes"][1].update(initial_k=10, capacity_j_per_k=0.4, power_w=0)
        report = ensemble(
            "transient",
            dict(network=network, dt_s=0.5, steps=12),
            ["network", "nodes", "heater", "capacity_j_per_k"],
            {
                "first": [0, "nodes", "heater", "temperature_k"],
                "last": [11, "nodes", "heater", "temperature_k"],
                "storage": [11, "nodes", "heater", "stored_w"],
            },
            [0.1, 0.2, 0.4, 0.8],
        )
        for c, row in self.rows(report):
            ratio = c / (c + 0.5 * 0.1)
            self.assertAlmostEqual(row["first"], 4 + 6 * ratio, 11)
            self.assertAlmostEqual(row["last"], 4 + 6 * ratio**12, 11)
            self.assertAlmostEqual(row["storage"], -0.1 * 6 * ratio**12, 11)

    def test_temperature_dependent_material_table_with_common_calibration(self):
        model = dict(
            material=dict(kind="table", points=[[1, 2], [5, 10], [10, 20]]),
            temperatures_k=[2, 6, 9],
        )
        report = ensemble(
            "material",
            model,
            ["material", "points", 0, 1],
            {"k": [1, "k_w_mk"], "integral": [2, "integral_w_m"]},
            [0.9, 1, 1.1],
            mode="scale",
            also=[["material", "points", 1, 1], ["material", "points", 2, 1]],
        )
        for scale, row in self.rows(report):
            self.assertAlmostEqual(row["k"], 12 * scale, 12)
            self.assertAlmostEqual(row["integral"], (9**2 - 2**2) * scale, 12)

    def test_conducting_bar_geometry_and_heat_flux(self):
        report = ensemble(
            "reduce",
            example("bar"),
            ["vertices_m", 1, 0],
            {"shape": ["solid", "shape_m", 0, 0], "volume": ["volume_m3"]},
            [0.06, 0.1, 0.15],
            also=[["vertices_m", i, 0] for i in [3, 5, 7]],
        )
        for length, row in self.rows(report):
            self.assertAlmostEqual(row["shape"], 0.001 / length, 13)
            self.assertAlmostEqual(row["volume"], 0.001 * length, 13)
        report = ensemble(
            "field",
            example("bar_field"),
            ["patch_w", "heater"],
            {"hot": ["patch_mean_k", "heater"], "flux": ["heat_flux_w_m2", 1, 0]},
            [0.1, 0.2, 0.4],
        )
        for power, row in self.rows(report):
            self.assertAlmostEqual(row["hot"], 4 + 10 * power, 10)
            self.assertAlmostEqual(row["flux"], -power / 0.001, 8)

    def test_refined_contact_and_refusal_of_unconverged_fields(self):
        model = example("contacts")
        args = (
            ["contacts", "joint", "h_w_m2k"],
            {
                "hot": ["solution", "nodes", "heater", "temperature_k"],
                "joint": ["contacts", "joint", "from_mean_k"],
                "mean": ["parts", "bar", "volume_mean_k"],
            },
            [100, 200, 400],
        )
        report = ensemble("contacts", model, *args)
        for h, row in self.rows(report):
            joint = 4 + 0.4 / (0.001 * h)
            self.assertAlmostEqual(row["joint"], joint, 8)
            self.assertAlmostEqual(row["hot"], joint + 4, 8)
            self.assertAlmostEqual(row["mean"], joint + 2, 8)
        model["options"]["max_levels"] = 1
        report = ensemble("contacts", model, *args)
        self.assertEqual(report["failed"], 3)
        self.assertIn("refinement stopped", report["nominal"]["error"])
        self.assertFalse(report["outputs"])

    def test_local_radiation_and_two_stage_cooling_close_each_balance(self):
        model = example("coupled")
        report = ensemble(
            "coupled",
            model,
            ["radiation", "surfaces", 0, "emissivity"],
            {
                "temp": ["parts", "bar", "maximum_k"],
                "heat": ["radiation", "part_balances", "bar", "radiation_w"],
                "bath": ["solution", "nodes", "bath", "temperature_k"],
            },
            [0.25, 0.5, 0.75],
        )
        for epsilon, row in self.rows(report):
            power = 5.670374419e-8 * 0.001 * epsilon * (300**4 - row["temp"] ** 4)
            self.assertAlmostEqual(row["heat"], power, 8)
            # The map gives 2 + 0.1*3 + 2Q K. The two resistances are 10 + 5 K/W.
            self.assertAlmostEqual(row["bath"], 2.3 + 2 * power, 8)
            self.assertAlmostEqual(row["temp"], 2.3 + 17 * power, 7)

    def test_trace_and_exchange_with_black_surroundings(self):
        env = dict(node="room", temperature_k=300)
        probe = dict(
            node="plate",
            temperature_k=40,
            absorptance=0.7,
            center_m=[0, 0, 0],
            normal=[0, 0, 1],
            shape=dict(kind="disk", radius_m=0.01),
        )
        report = ensemble(
            "trace",
            dict(environment=env, probe=probe, surfaces=[], rays=64),
            ["probe", "shape", "radius_m"],
            {"q": ["net_absorbed_w"]},
            [0.01, 0.02, 0.03],
        )
        factor = 5.670374419e-8 * math.pi * (300**4 - 40**4)
        for radius, row in self.rows(report):
            self.assertAlmostEqual(row["q"], factor * 0.7 * radius**2, 12)
        panel = dict(
            node="plate",
            temperature_k=40,
            emissivity=0.7,
            geometry=dict(
                kind="panel",
                center_m=[0, 0, 0],
                normal=[0, 0, 1],
                boundary=probe["shape"],
            ),
        )
        report = ensemble(
            "exchange",
            dict(environment=env, surfaces=[panel], rays=64),
            ["surfaces", 0, "emissivity"],
            {"q": ["net_absorbed_w", "plate"]},
            [0.25, 0.5, 1],
        )
        for epsilon, row in self.rows(report):
            self.assertAlmostEqual(row["q"], 2 * factor * epsilon * 0.01**2, 12)

    def test_uncertainty_reads_stl_relative_to_scene_directory(self):
        with tempfile.TemporaryDirectory() as temp:
            Path(temp, "panel.stl").write_text(
                "solid panel\nfacet normal 0 0 1\nouter loop\n"
                "vertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\n"
                "endloop\nendfacet\nendsolid panel\n"
            )
            scene = dict(
                environment=dict(node="room", temperature_k=300),
                probe=dict(
                    node="plate",
                    temperature_k=40,
                    absorptance=1,
                    geometry=dict(kind="stl", path="panel.stl", scale_m=0.1),
                ),
                surfaces=[],
                rays=64,
            )
            config = dict(
                model={"trace": scene},
                parameters=[
                    dict(
                        name="x",
                        path=["probe", "geometry", "scale_m"],
                        distribution=dict(kind="uniform", min=0.05, max=0.2),
                    )
                ],
                outputs=[dict(name="area", path=["area_m2"])],
                samples=8,
                include_samples=True,
            )
            for scale, row in self.rows(hmd.uncertainty(config, base_dir=temp)):
                self.assertAlmostEqual(row["area"], 0.5 * scale**2, 12)

    def test_replicate_statistics_and_custom_quantiles(self):
        config = example("uncertainty")
        config["outputs"][0]["upper"] = 6.503
        config.update(
            samples=4096,
            replicates=16,
            include_samples=True,
            quantiles=[0.0, 0.27, 0.9, 1.0],
        )
        report = hmd.uncertainty(config)
        self.assertEqual(report["failed"], 0)
        xs = [4 + r["inputs"]["power_w"] / 0.1 for r in report["cases"]]
        means = [statistics.mean(xs[i : i + 256]) for i in range(0, len(xs), 256)]
        t = report["outputs"]["heater_k"]
        self.assertAlmostEqual(t["mean"], statistics.mean(xs), 13)
        self.assertAlmostEqual(t["std_dev"], statistics.stdev(xs), 13)
        self.assertAlmostEqual(t["mean_se"], statistics.stdev(means) / 4, 14)
        frequencies = [
            statistics.mean(x <= 6.503 for x in xs[i : i + 256])
            for i in range(0, len(xs), 256)
        ]
        self.assertAlmostEqual(
            t["limits"]["fraction_se"], statistics.stdev(frequencies) / 4, 14
        )
        self.assertEqual(t["limits"], report["joint_limits"])
        qs = statistics.quantiles(xs, n=100, method="inclusive")
        for q, value in zip(
            t["quantiles"], [min(xs), qs[26], qs[89], max(xs)], strict=True
        ):
            self.assertAlmostEqual(q["value"], value, 13)

    def test_independent_monte_carlo_and_weighted_discrete_observations(self):
        config = example("uncertainty")
        config.update(samples=10000, method="monte_carlo", include_samples=True)
        config["parameters"][0]["distribution"] = dict(
            kind="discrete", values=[0.3, 0.1, 0.2], weights=[1, 1, 2]
        )
        report = hmd.uncertainty(config)
        xs = [r["inputs"]["power_w"] for r in report["cases"]]
        passed = [int(x <= 0.25) for x in xs]
        limits = report["joint_limits"]
        self.assertAlmostEqual(limits["fraction_within"], statistics.mean(passed), 14)
        self.assertAlmostEqual(
            limits["fraction_se"], statistics.stdev(passed) / 100, 14
        )
        self.assertAlmostEqual(statistics.mean(xs), 0.2, delta=0.003)
        self.assertAlmostEqual(limits["fraction_within"], 0.75, delta=0.015)

    def test_two_finite_intercepts_with_common_conductivity_and_correlated_inputs(self):
        # A single conductor has two finite thermal contacts. Solve the
        # two unknown wire temperatures by elimination for every draw.
        network = {
            "nodes": [
                dict(name="warm", fixed_k=280),
                dict(name="stage1", fixed_k=50),
                dict(name="stage2", fixed_k=5),
                dict(name="cold", fixed_k=1),
                dict(name="a", initial_k=60),
                dict(name="b", initial_k=10),
            ],
            "links": [],
        }
        for name, source, sink, g in [
            ("upper", "warm", "a", 1e-4),
            ("middle", "a", "b", 4e-5),
            ("lower", "b", "cold", 2e-5),
            ("first", "a", "stage1", 2e-3),
            ("second", "b", "stage2", 5e-4),
        ]:
            network["links"].append(
                {
                    "name": name,
                    "from": source,
                    "to": sink,
                    "law": dict(kind="conductance", w_per_k=g),
                }
            )

        def path(name):
            return ["links", name, "law", "w_per_k"]

        inputs = [
            dict(
                name="scale",
                path=path("upper"),
                mode="scale",
                also=[path("middle"), path("lower")],
                distribution=dict(kind="lognormal", median=1, log_std_dev=0.08),
            ),
            dict(
                name="warm",
                path=["nodes", "warm", "fixed_k"],
                distribution=dict(kind="uniform", min=275, max=285),
            ),
            dict(
                name="first",
                path=path("first"),
                distribution=dict(kind="lognormal", median=2e-3, log_std_dev=0.2),
            ),
            dict(
                name="second",
                path=path("second"),
                distribution=dict(kind="lognormal", median=5e-4, log_std_dev=0.1),
            ),
        ]
        keys = ["second", "scale", "first"]
        matrix = [[1, 0.3, 0.6], [0.3, 1, -0.1], [0.6, -0.1, 1]]
        config: hmd.Model = dict(
            model={"solve": network},
            parameters=inputs,
            outputs=[dict(name="cold", path=["nodes", "cold", "load_w"])],
            gaussian_copula=dict(parameters=keys, correlation=matrix),
            samples=4096,
            seed=732,
            include_samples=True,
        )
        report = hmd.uncertainty(config)
        self.assertEqual(report["failed"], 0)
        samples = [row["inputs"] for row in report["cases"]]
        for row in report["cases"]:
            x = row["inputs"]
            g, h, k = (x["scale"] * v for v in (1e-4, 4e-5, 2e-5))
            a, b = g + h + x["first"], h + k + x["second"]
            p, q = g * x["warm"] + 50 * x["first"], k + 5 * x["second"]
            t = (a * q + h * p) / (a * b - h * h)
            self.assertAlmostEqual(row["outputs"]["cold"], k * (t - 1), 13)
        logs = [[math.log(x[key]) for x in samples] for key in keys]
        for i, col in enumerate(logs):
            for j in range(i):
                self.assertAlmostEqual(
                    statistics.correlation(col, logs[j]), matrix[i][j], delta=0.04
                )
        config["gaussian_copula"]["correlation"] = [
            [1, 0.9, 0.9],
            [0.9, 1, -0.9],
            [0.9, -0.9, 1],
        ]
        with self.assertRaisesRegex(hmd.ModelError, "positive definite"):
            hmd.uncertainty(config)

    def test_two_stage_example_and_invalid_inputs(self):
        model = cooler_study(samples=512)
        report = hmd.uncertainty(model)
        self.assertEqual(report["failed"], 0)
        self.assertEqual(report["solved"], 512)
        self.assertNotIn("cases", report)
        self.assertAlmostEqual(report["nominal"]["outputs"]["sensor_k"], 2.890, 3)
        self.assertEqual(len(report["outputs"]["sensor_k"]["correlations"]), 4)
        model["parameters"][0]["path"] = ["nodes", 0, "missing"]
        with self.assertRaisesRegex(hmd.ModelError, "shield_emissivity"):
            hmd.uncertainty(model)


if __name__ == "__main__":
    unittest.main()
