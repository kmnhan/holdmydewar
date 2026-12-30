"""Check the names in UTF-8 solver results and diagnostics."""

import unittest

import holdmydewar as hmd


class NodeNames(unittest.TestCase):
    def test_solver_preserves_names_in_results_and_errors(self):
        name = "센서 A"
        result = hmd.solve({"nodes": [{"name": name, "fixed_k": 4}]})
        self.assertEqual(result["nodes"][name]["temperature_k"], 4)
        with self.assertRaisesRegex(hmd.ModelError, name):
            hmd.solve({"nodes": [{"name": name, "initial_k": 4}]})


if __name__ == "__main__":
    unittest.main()
