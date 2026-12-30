"""Verify the grid interface for designs with and without viable equilibria."""

import csv
import io
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import holdmydewar as hmd


class OperatingRangeTests(unittest.TestCase):
    def setUp(self):
        self.model = json.loads(
            (hmd.ROOT / "examples/base_temperatures.json").read_text()
        )
        self.axes = json.loads((hmd.ROOT / "examples/operating_range.json").read_text())

    def test_check_every_contact_drop(self):
        report = hmd.sweep(self.model, self.axes)
        self.assertEqual(report["solved"], 81)
        self.assertEqual(report["failed"], 0)
        self.assertEqual(report["nominal"]["solution"], hmd.solve(self.model))
        for row in report["cases"]:
            s = row["solution"]
            inputs = row["inputs"]
            t = {n: state["temperature_k"] for n, state in s["nodes"].items()}
            q = s["nodes"]["second"]["removed_w"]
            self.assertAlmostEqual(
                (t["plate"] - t["second"]) * inputs["cold_link_w_per_k"], q
            )
            self.assertAlmostEqual(
                (t["sensor"] - t["plate"]) * inputs["mount_w_per_k"],
                0.003 + s["links"]["stray aperture"]["heat_w"],
            )
            self.assertAlmostEqual(
                s["nodes"]["plate"]["applied_w"], inputs["plate_power_w"]
            )
            e = inputs["shield_emissivity"]
            expected = (
                0.24
                * 5.670374419e-8
                * (t["shield"] ** 4 - 295**4)
                / (1 / e + 0.24 / 0.36 * (1 / 0.16 - 1))
            )
            self.assertAlmostEqual(s["links"]["vessel IR"]["heat_w"], expected)

    def test_mixed_grid_csv_preserves_case_numbers_and_errors(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "grid.json"
            path.write_text(
                json.dumps(
                    [
                        dict(
                            name="heater",
                            path=["nodes", "plate", "power_w"],
                            values=[0.02, 9, 0.05],
                        )
                    ]
                )
            )
            script = hmd.ROOT / "python/base_temperatures.py"
            args = [sys.executable, str(script), "--sweep", str(path)]
            rows = subprocess.run([*args, "--rows"], capture_output=True, text=True)
            self.assertEqual(rows.returncode, 1, rows.stderr)
            table = list(csv.DictReader(io.StringIO(rows.stdout)))
            self.assertEqual(len(table), 3)
            self.assertEqual(table[1]["case"], "1")
            self.assertIn("load", table[1]["error"])
            self.assertEqual(table[1]["sensor.temperature_k"], "")
            self.assertLess(
                float(table[0]["sensor.temperature_k"]),
                float(table[2]["sensor.temperature_k"]),
            )
            self.assertEqual(table[2]["error"], "")
            summary = subprocess.run(args, capture_output=True, text=True)
            self.assertEqual(summary.returncode, 1)
            self.assertIn("2 grid cases solved, 1 failed", summary.stdout)
            self.assertIn("Case 1 failed", summary.stdout)


if __name__ == "__main__":
    unittest.main()
