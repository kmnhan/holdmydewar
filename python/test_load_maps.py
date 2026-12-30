"""Round-trip checks for a manufacturer-style two-stage load table."""

import json
import tempfile
import unittest
from itertools import product
from pathlib import Path

import holdmydewar as hmd


def temperature(x, y):
    return [21 + 0.5 * x + 2 * y - 0.05 * x * y, 2.5 + 3 * y - 0.01 * x + 0.02 * x * y]


class LoadMaps(unittest.TestCase):
    def setUp(self):
        self.model = json.loads(
            (hmd.ROOT / "examples/base_temperatures.json").read_text()
        )
        self.stages = ["first", "second"]
        self.rows = [
            [a, b, *temperature(a, b)]
            for a, b in product([0, 8, 20, 50], [0, 0.2, 0.7, 2])
        ]

    def test_example_recovers_all_map_temperatures_and_contacts(self):
        result = hmd.solve(self.model)
        nodes = result["nodes"]
        first, second = (nodes[name] for name in self.stages)
        ta, tb = temperature(first["load_w"], second["load_w"])
        for node, temp in zip((first, second), (ta, tb), strict=True):
            self.assertAlmostEqual(node["temperature_k"], temp, places=10)
        self.assertAlmostEqual(
            nodes["shield"]["temperature_k"] - ta, first["load_w"] / 1.8, places=10
        )
        self.assertAlmostEqual(
            nodes["plate"]["temperature_k"] - tb, second["load_w"] / 0.22, places=10
        )
        self.assertAlmostEqual(
            nodes["sensor"]["temperature_k"] - nodes["plate"]["temperature_k"],
            (0.003 + result["links"]["stray aperture"]["heat_w"]) / 0.015,
            places=10,
        )
        self.assertLess(result["max_residual_w"], 1e-10)

    def test_rows_and_csv_transpose_neither_stages_nor_axes(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "grid.csv"
            path.write_text(
                "first_w,second_w,first_k,second_k\n"
                + "".join(
                    ",".join(str(x) for x in row) + "\n" for row in reversed(self.rows)
                ),
                encoding="utf-8-sig",
            )
            grid = hmd.load_map_csv(path, self.stages, initial_w=[20, 0.7])
            self.assertEqual(
                grid, hmd.load_map(self.stages, self.rows, initial_w=[20, 0.7])
            )
            path.write_text("first_k,second_k,first_w,second_w\n0,0,1,2\n")
            with self.assertRaisesRegex(ValueError, "columns"):
                hmd.load_map_csv(path, self.stages)
        self.model["load_maps"] = [grid]
        runs = hmd.batch(
            [
                self.model,
                dict(self.model, load_maps=[hmd.load_map(self.stages, self.rows)]),
            ]
        )
        for name in runs[0]["nodes"]:
            self.assertAlmostEqual(
                runs[0]["nodes"][name]["temperature_k"],
                runs[1]["nodes"][name]["temperature_k"],
                places=9,
            )

    def test_reject_incomplete_tables_and_ambiguous_input(self):
        for rows in [
            self.rows[:-1],
            self.rows + self.rows[:1],
            [],
            [[1, 2, 3]],
            [[1, 2, 3, 4, 5]],
            [[1, 2, 3, float("nan")]],
            [[0, 0, 0, -1]],
        ]:
            with self.assertRaises(ValueError):
                hmd.load_map(self.stages, rows)
        for names in [["same", "same"], ["one"], "ab", ["first", " "]]:
            with self.assertRaises(ValueError):
                hmd.load_map(names, self.rows)
        for guess in [[1], [-0.1, 0], [0, 2.5]]:
            with self.assertRaises(ValueError):
                hmd.load_map(self.stages, self.rows, initial_w=guess)


if __name__ == "__main__":
    unittest.main()
