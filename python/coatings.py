"""Compare screen coatings and cold mount conductances.

The CSV output gives one row for each combination of surface emissivities
and mount conductance. Use mass_k to compare cold mass temperatures.
"""

import argparse
import csv
import json
import sys
from copy import deepcopy
from itertools import product
from math import pi

import holdmydewar as hmd
from _example_args import EXAMPLES, ray_count


def example(name):
    return json.loads((EXAMPLES / name).read_text(encoding="utf-8"))


def optics(outside, inside, rays):
    """Calculate radiation exchange for the outer and inner screen emissivities."""
    scene = example("shells.json")
    mass, screen = scene["surfaces"]
    mass["back"] = {"emissivity": 0}  # interior of solid cold mass
    screen.update(emissivity=outside, back={"emissivity": inside})
    scene.update(rays=rays, max_bounces=512)
    result = hmd.exchange(scene)
    # Independent analytical comparison for diffuse concentric spheres.
    radius = mass["geometry"]["radius_m"]
    ratio = radius / screen["geometry"]["radius_m"]
    exact = 4 * pi * radius**2 / (1 / mass["emissivity"] + ratio**2 * (1 / inside - 1))
    gap = next(p for p in result["pairs"] if {p["from"], p["to"]} == {"screen", "mass"})
    if abs(gap["exchange_area_m2"] - exact) > 6 * gap["se_m2"] + 1.0e-8:
        raise ArithmeticError("gap exchange differs from analytical concentric spheres")
    return result["links"], gap["se_m2"]


def build(links, mount_w_per_k):
    """Connect the screen and cold mass to the two cooler stages."""
    model = example("refrigerator.json")
    # Replace the reference point with two smaller background loads.
    model["nodes"][0]["power_w"] = 1.0
    model["nodes"][1]["power_w"] = 0.05
    model["nodes"].extend(
        [
            {"name": "ambient", "fixed_k": 295.0},
            {"name": "screen", "initial_k": 50.0},
            {"name": "mass", "initial_k": 5.0},
        ]
    )
    model["links"] = [
        *deepcopy(links),
        {
            "name": "screen mount",
            "from": "screen",
            "to": "first",
            "law": {"kind": "conductance", "w_per_k": 1.0},
        },
        {
            "name": "cold contact",
            "from": "mass",
            "to": "second",
            "law": {"kind": "conductance", "w_per_k": mount_w_per_k},
        },
        {
            "name": "support",
            "from": "screen",
            "to": "mass",
            "law": {
                "kind": "solid",
                "geometry": {"kind": "rod", "area_m2": 1.0e-5, "length_m": 0.25},
                "material": {"kind": "stainless304"},
            },
        },
    ]
    return model


def study(rays=32768):
    """Calculate twelve combinations of emissivity and mount conductance."""
    settings, models = [], []
    for outside, inside in product((0.025, 0.060), (0.05, 0.25, 0.75)):
        links, se = optics(outside, inside, rays)
        for g in (0.1, 1.0):
            settings.append((outside, inside, g, se))
            models.append(build(links, g))
    rows = []
    for (outside, inside, g, se), solution in zip(
        settings, hmd.batch(models), strict=True
    ):
        nodes = solution["nodes"]
        flows = solution["links"]
        support = flows["support"]["heat_w"]
        rad = next(
            q["heat_w"] if q["to"] == "mass" else -q["heat_w"]
            for name, q in flows.items()
            if name != "support" and {q["from"], q["to"]} == {"screen", "mass"}
        )
        rows.append(
            dict(
                outside=outside,
                inside=inside,
                mount_w_per_k=g,
                gap_se_m2=se,
                first_k=nodes["first"]["temperature_k"],
                first_w=nodes["first"]["removed_w"],
                screen_k=nodes["screen"]["temperature_k"],
                second_k=nodes["second"]["temperature_k"],
                second_w=nodes["second"]["removed_w"],
                mass_k=nodes["mass"]["temperature_k"],
                radiation_w=rad,
                conduction_w=support,
                imbalance_w=solution["imbalance_w"],
            )
        )
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--rays",
        type=ray_count,
        default=32768,
        metavar="N",
        help="Specify two or more ray histories per emitting side. The default is %(default)s.",
    )
    args = parser.parse_args()
    try:
        rows = study(rays=args.rays)
    except (ValueError, OSError, ArithmeticError) as error:
        parser.error(str(error))
    writer = csv.DictWriter(sys.stdout, fieldnames=rows[0].keys())
    writer.writeheader()
    writer.writerows(rows)
