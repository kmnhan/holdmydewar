"""Verify the example commands and the results in the example library."""

import csv
import io
import json
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import contact_strip
import holdmydewar as hmd
import shield_span


def example(name, *args, success=True):
    process = subprocess.run(
        [sys.executable, f"python/{name}.py", *args],
        cwd=hmd.ROOT,
        text=True,
        capture_output=True,
    )
    if (process.returncode == 0) != success:
        raise AssertionError(f"{name} {args}: {process.stdout}\n{process.stderr}")
    return process.stdout if success else process.stderr


class ExampleTests(unittest.TestCase):
    def test_help_for_each_study(self):
        for name in (
            "base_temperatures",
            "coatings",
            "contact_strip",
            "heated_part",
            "radiation_strip",
            "shield_span",
            "temperature_limits",
        ):
            with self.subTest(name=name):
                self.assertIn("--help", example(name, "--help"))

    def test_sensor_limits(self):
        text = example("temperature_limits")
        self.assertIn("16384 cases solved, 0 failed.", text)
        self.assertIn("Mean sensor temperature = 3.1067 K", text)
        self.assertIn("Fraction at or below 3.2 K = 69.82%", text)
        self.assertIn(
            "replicates", example("temperature_limits", "--samples", "7", success=False)
        )
        r = json.loads(example("temperature_limits", "--samples", "64", "--json"))
        self.assertEqual(r["solved"], 64)

    def test_time_to_ten_kelvin(self):
        # Integrate C(T) / [G (T - T_eq)] over the two linear intervals.
        def interval(low, high, slope, intercept):
            equilibrium = 4 + 0.01 / 0.08
            ratio = (high - equilibrium) / (low - equilibrium)
            return (
                slope * (high - low)
                + (slope * equilibrium + intercept) * math.log(ratio)
            ) / 0.08

        exact = interval(30, 50, 0.04, 0) + interval(10, 30, 0.05, -0.3)
        self.assertAlmostEqual(exact, 21.943688, 6)
        case = json.loads((hmd.ROOT / "examples/cooldown.json").read_text())
        last_error = math.inf
        for level, expected in enumerate(
            (23.999, 22.973, 22.458, 22.200, 22.072, 22.008, 21.976)
        ):
            dt = case["dt_s"] / 2**level
            states = hmd.transient(case["network"], dt, case["steps"] * 2**level)
            temperatures = [50.0] + [
                s["nodes"]["block"]["temperature_k"] for s in states
            ]
            self.assertAlmostEqual(temperatures[-1], 4.125, 6)
            i = next(i for i, t in enumerate(temperatures) if t <= 10)
            hot, cold = temperatures[i - 1 : i + 1]
            time = dt * (i - 1 + (hot - 10) / (hot - cold))
            self.assertAlmostEqual(time, expected, 3)
            error = abs(time - exact)
            self.assertLess(error, last_error)
            last_error = error
        self.assertLess(last_error, 0.05)

    def test_csv_and_embedded_cooler_map(self):
        model = json.loads((hmd.ROOT / "examples/base_temperatures.json").read_text())
        grid = hmd.load_map_csv(
            hmd.ROOT / "examples/cooler_map.csv", ["first", "second"]
        )
        self.assertEqual([grid], model["load_maps"])
        result = json.loads(
            example("base_temperatures", "--csv", "examples/cooler_map.csv", "--json")
        )
        self.assertEqual(result, hmd.solve(model))
        self.assertAlmostEqual(result["nodes"]["sensor"]["temperature_k"], 2.890, 3)

    def test_sensor_mount_comparison_in_readme(self):
        model = json.loads((hmd.ROOT / "examples/base_temperatures.json").read_text())
        mount = next(link for link in model["links"] if link["name"] == "mount")
        for conductance, expected in [(0.015, 2.890), (0.005, 3.313)]:
            with self.subTest(conductance=conductance):
                mount["law"]["w_per_k"] = conductance
                result = hmd.solve(model)
                nodes, links = result["nodes"], result["links"]
                self.assertAlmostEqual(nodes["second"]["temperature_k"], 2.517, 3)
                self.assertAlmostEqual(nodes["plate"]["temperature_k"], 2.679, 3)
                sensor = nodes["sensor"]["temperature_k"]
                self.assertAlmostEqual(sensor, expected, 3)
                power = nodes["sensor"]["applied_w"] + links["stray aperture"]["heat_w"]
                self.assertAlmostEqual(links["mount"]["heat_w"], power, delta=1e-11)
                self.assertAlmostEqual(power * 1000, 3.172, 3)
                self.assertAlmostEqual(
                    sensor - nodes["plate"]["temperature_k"],
                    power / conductance,
                    delta=1e-8,
                )

    def test_span_at_uniform_flux(self):
        data = example("shield_span", "--span-m", "12")
        rows = list(csv.DictReader(io.StringIO(data)))
        self.assertEqual(len(rows), 6)
        uniform = [row for row in rows if row["load"] == "uniform"]
        self.assertEqual([row["segments"] for row in uniform], ["16", "32", "64"])
        for row in uniform:
            # Each support removes half of 3 W/m² over 12 m².
            self.assertEqual(float(row["left_w"]), 18.0)
            self.assertEqual(float(row["right_w"]), 18.0)
            self.assertAlmostEqual(float(row["center_k"]), 64.4635, 4)

    def test_coatings_ray_count(self):
        rows = []
        for args in ((), ("--rays", "65536")):
            data = example("coatings", *args)
            cases = list(csv.DictReader(io.StringIO(data)))
            self.assertEqual(len(cases), 12)
            self.assertAlmostEqual(float(cases[0]["mass_k"]), 3.2412, 4)
            rows.append(cases[0])
        self.assertLess(float(rows[1]["gap_se_m2"]), float(rows[0]["gap_se_m2"]))

    def test_example_input_errors(self):
        for name, flag, value in (
            ("shield_span", "--span-m", "0"),
            ("shield_span", "--span-m", "nan"),
            ("coatings", "--rays", "1"),
            ("heated_part", "--rays", "-1"),
            ("heated_part", "--power-w", "inf"),
            ("heated_part", "--refinement", "0"),
            ("contact_strip", "--tolerance-mk", "-1"),
            ("contact_strip", "--length-mm", "-3"),
            ("contact_strip", "--length-mm", "0"),
            ("radiation_strip", "--center-mm", "nan"),
        ):
            with self.subTest(name=name, flag=flag, value=value):
                error = example(name, flag, value, success=False)
                self.assertIn("error:", error)
                self.assertIn(flag, error.splitlines()[-1])
                self.assertNotIn("Traceback", error)
                self.assertNotIn("usize", error)

    def test_invalid_dimensions(self):
        for length in (-0.003, 0.0, float("nan"), float("inf")):
            with self.subTest(length=length):
                with self.assertRaises(ValueError):
                    contact_strip.strip(length=length)
                with self.assertRaises(ValueError):
                    shield_span.build(length, 16)

    def test_sweep_summary(self):
        case = json.loads((hmd.ROOT / "examples/sweep.json").read_text())
        with tempfile.TemporaryDirectory() as directory:
            model = Path(directory) / "model.json"
            axes = Path(directory) / "axes.json"
            model.write_text(json.dumps(case["network"]))
            axes.write_text(json.dumps(case["axes"]))
            summary = example("base_temperatures", "--network", model, "--sweep", axes)
        self.assertIn("3 grid cases solved, 0 failed", summary)
        self.assertIn("Heat removal (W)", summary)
        self.assertNotIn("negative value", summary)
        self.assertNotIn("only cases", summary)

    def test_surface_and_volume_use_distinct_files(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "field.vtk"
            error = example(
                "radiation_strip", "--vtk", path, "--surface-vtk", path, success=False
            )
            self.assertIn("separate files", error)
            self.assertFalse(path.exists())


if __name__ == "__main__":
    unittest.main()
