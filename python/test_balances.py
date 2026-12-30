"""Seeded comparisons with independent scalar roots and constructed equilibria."""

import json
import math
import random
import unittest

import holdmydewar as hmd


def make_case(rng):
    hot = rng.uniform(200, 310)
    bath = rng.uniform(0.1, 20)
    area = 10 ** rng.uniform(-7, -1)
    emissivity = rng.uniform(0.01, 1)
    shape = 10 ** rng.uniform(-7, -3)
    exponent = rng.uniform(0, 3)
    k = rng.uniform(0.1, 10)
    guess = rng.choice([0.0, rng.uniform(bath, hot), hot])
    network = {
        "nodes": [
            {"name": "bath", "fixed_k": bath},
            {"name": "hot", "fixed_k": hot},
            {"name": "screen", "initial_k": guess},
        ],
        "links": [
            {
                "name": "IR",
                "from": "hot",
                "to": "screen",
                "law": {
                    "kind": "effective_radiation",
                    "exchange_area_m2": area * emissivity,
                },
            },
            {
                "name": "support",
                "from": "screen",
                "to": "bath",
                "law": {
                    "kind": "solid",
                    "geometry": {"kind": "shape_factor", "factor_m": shape},
                    "material": {
                        "kind": "power",
                        "k_ref_w_mk": k,
                        "t_ref_k": 100.0,
                        "exponent": exponent,
                    },
                },
            },
        ],
    }

    # Both heat rates have a known closed form and their difference is
    # strictly decreasing. Bisection requires no slopes or initial guesses.
    coefficient = shape * k / (100**exponent * (1 + exponent))
    left, right = bath, hot
    for _ in range(65):
        t = (left + right) / 2
        incoming = area * emissivity * 5.670374419e-8 * (hot**4 - t**4)
        outgoing = coefficient * (t ** (1 + exponent) - bath ** (1 + exponent))
        if incoming > outgoing:
            left = t
        else:
            right = t
    return network, t, incoming


def series_case(rng, count, initial_k):
    """Solve a chain from the bath outwards using the total downstream power."""
    loads = [10 ** rng.uniform(-6, -3) for _ in range(count)]
    nodes = [{"name": "0", "fixed_k": 4.0}]
    links = []
    expected = {}
    t = 4.0
    for i, power in enumerate(loads, 1):
        q = math.fsum(loads[i - 1 :])
        if i % 3 == 0:
            g = 10 ** rng.uniform(-3, 1)
            law = {"kind": "conductance", "w_per_k": g}
            t += q / g
        elif i % 3 == 1:
            area = 10 ** rng.uniform(-3, -1)
            law = {"kind": "effective_radiation", "exchange_area_m2": area}
            t = (t**4 + q / (area * 5.670374419e-8)) ** 0.25
        else:
            # k(T) = T, so the integral of k is the difference of T² / 2.
            shape = 10 ** rng.uniform(-4, -2)
            law = {
                "kind": "solid",
                "geometry": {"kind": "shape_factor", "factor_m": shape},
                "material": {
                    "kind": "power",
                    "k_ref_w_mk": 1.0,
                    "t_ref_k": 1.0,
                    "exponent": 1.0,
                },
            }
            t = math.sqrt(t * t + 2 * q / shape)
        name = str(i)
        expected[name] = t, q
        nodes.append({"name": name, "initial_k": initial_k, "power_w": power})
        links.append({"name": name, "from": name, "to": str(i - 1), "law": law})
    rng.shuffle(nodes)
    rng.shuffle(links)
    return {"nodes": nodes, "links": links}, expected


def coupled_case(rng, grid, start):
    # Choose stage loads first and evaluate the generating polynomials
    # directly. Neither interpolation nor any holdmydewar heat laws are used.
    q1 = rng.uniform(0.1, 46)
    q2 = 10 ** rng.uniform(-3, 0.25)
    first = 21 + 0.5 * q1 + 2 * q2 - 0.05 * q1 * q2
    second = 2.5 - 0.01 * q1 + 3 * q2 + 0.02 * q1 * q2
    shield = first + 10 ** rng.uniform(-0.8, 1.35)
    plate = second + 10 ** rng.uniform(-1.65, 0.45)
    sensor = plate + 10 ** rng.uniform(-1.65, 0.65)
    heater = q2 * rng.uniform(0.05, 0.8)
    bypass = 0.1 * q2

    # Work backwards from the desired heat streams to physical link
    # parameters. A fraction of the warm load passes through the shield.
    def ir(a, b, q, t, u):
        area = q / (5.670374419e-8 * (t**4 - u**4))
        return {
            "name": a + " to " + b,
            "from": a,
            "to": b,
            "law": dict(kind="effective_radiation", exchange_area_m2=area),
        }

    def contact(a, b, q, t, u):
        return {
            "name": a + " to " + b,
            "from": a,
            "to": b,
            "law": dict(kind="conductance", w_per_k=q / (t - u)),
        }

    model = dict(
        nodes=[
            dict(name="ambient", fixed_k=295),
            dict(name="first"),
            dict(name="second"),
            dict(name="shield", initial_k=rng.uniform(20, 100)),
            dict(
                name="plate", initial_k=rng.uniform(2, 15), power_w=q2 - heater - bypass
            ),
            dict(name="sensor", initial_k=rng.uniform(2, 15), power_w=heater),
        ],
        load_maps=[dict(grid, initial_w=start)],
        links=[
            ir("ambient", "shield", q1 + bypass, 295, shield),
            ir("shield", "plate", bypass, shield, plate),
            contact("shield", "first", q1, shield, first),
            contact("sensor", "plate", heater, sensor, plate),
            {
                "name": "cold joint",
                "from": "plate",
                "to": "second",
                "law": dict(
                    kind="power_contact",
                    g_ref_w_per_k=8 * q2 / (plate**2 - second**2),
                    temperature=dict(t_ref_k=4, exponent=1, min_k=1, max_k=40),
                ),
            },
        ],
    )
    targets = dict(
        first=first, second=second, shield=shield, plate=plate, sensor=sensor
    )
    return model, targets, (q1, q2)


class RandomBalanceTests(unittest.TestCase):
    def test_mixed_series_paths(self):
        for initial in (10.0, 50.0, 300.0):
            for size in (3, 8, 16, 32):
                rng = random.Random(110)
                cases = [series_case(rng, size, initial) for _ in range(32)]
                solutions = hmd.batch([model for model, _ in cases])
                for index, ((_, expected), solution) in enumerate(
                    zip(cases, solutions, strict=True)
                ):
                    with self.subTest(size=size, start=initial, case=index):
                        for name, (t, q) in expected.items():
                            node = solution["nodes"][name]
                            link = solution["links"][name]
                            self.assertAlmostEqual(node["temperature_k"], t, delta=2e-8)
                            self.assertAlmostEqual(link["heat_w"], q, delta=2e-11)

    def test_constructed_coupled_equilibria(self):
        grid = json.loads((hmd.ROOT / "examples/base_temperatures.json").read_text())[
            "load_maps"
        ][0]
        rng = random.Random(30213)
        starts = ([0, 0], [50, 2], [8, 0.7], [20, 0.2])
        cases = [coupled_case(rng, grid, starts[i % 4]) for i in range(1536)]
        solutions = hmd.batch([n for n, _, _ in cases])
        for i, ((_, targets, powers), s) in enumerate(
            zip(cases, solutions, strict=True)
        ):
            with self.subTest(case=i):
                for n, t in targets.items():
                    self.assertAlmostEqual(
                        s["nodes"][n]["temperature_k"], t, delta=1e-8
                    )
                for n, q in zip(("first", "second"), powers, strict=True):
                    self.assertAlmostEqual(s["nodes"][n]["removed_w"], q, delta=2e-11)
                self.assertLess(s["max_residual_w"], 2e-11)

    def test_mixed_balances(self):
        rng = random.Random(14611)
        cases = [make_case(rng) for _ in range(1000)]
        solutions = hmd.batch([n for n, _, _ in cases])
        self.assertEqual(len(solutions), len(cases))
        for i, ((_, t, q), s) in enumerate(zip(cases, solutions, strict=True)):
            with self.subTest(case=i):
                self.assertAlmostEqual(
                    s["nodes"]["screen"]["temperature_k"], t, delta=2.0e-8
                )
                self.assertAlmostEqual(s["nodes"]["bath"]["load_w"], q, delta=2.0e-11)
                self.assertLess(abs(s["imbalance_w"]), 2.0e-11)
