"""Estimate the effect of uncertain heat loads and conductances on a sensor."""

import argparse
import json
import math
import sys

import holdmydewar as hmd
from _example_args import EXAMPLES, positive_number


def study(samples=16384, seed=42, limit_k=3.2):
    """Select four independent inputs for the synthetic two-stage cooler."""
    model = json.loads((EXAMPLES / "base_temperatures.json").read_text())
    parameters = [
        {
            "name": "shield_emissivity",
            "path": ["links", "vessel IR", "law", "emissivity"],
            "distribution": {"kind": "uniform", "min": 0.05, "max": 0.25},
        },
        {
            "name": "plate_power_w",
            "path": ["nodes", "plate", "power_w"],
            "distribution": {
                "kind": "triangular",
                "min": 0.005,
                "mode": 0.025,
                "max": 0.1,
            },
        },
        {
            "name": "cold_link_w_per_k",
            "path": ["links", "cold link", "law", "w_per_k"],
            "distribution": {"kind": "log_uniform", "min": 0.08, "max": 0.5},
        },
        {
            "name": "mount_w_per_k",
            "path": ["links", "mount", "law", "w_per_k"],
            "distribution": {
                "kind": "lognormal",
                "median": 0.015,
                "log_std_dev": math.log(1.5),
            },
        },
    ]
    outputs = [
        {
            "name": "sensor_k",
            "path": ["nodes", "sensor", "temperature_k"],
            "upper": limit_k,
        },
        {"name": "second_w", "path": ["nodes", "second", "load_w"]},
    ]
    return dict(
        model={"solve": model},
        parameters=parameters,
        outputs=outputs,
        samples=samples,
        seed=seed,
        replicates=8,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--samples",
        type=int,
        default=16384,
        help="Total sample count in eight equal groups.",
    )
    parser.add_argument(
        "--seed", type=int, default=42, help="Random seed for the input distributions."
    )
    parser.add_argument(
        "--limit-k",
        type=positive_number,
        default=3.2,
        help="Upper limit on sensor temperature in K.",
    )
    parser.add_argument(
        "--json", action="store_true", help="Write the complete report in JSON format."
    )
    args = parser.parse_args()
    try:
        report = hmd.uncertainty(study(args.samples, args.seed, args.limit_k))
    except hmd.ModelError as e:
        parser.error(str(e))
    if args.json:
        print(json.dumps(report, indent=2))
        return
    print(f"{report['solved']} cases solved, {report['failed']} failed.")
    if "error" in report["nominal"]:
        sys.exit(report["nominal"]["error"])
    if report["failed"]:
        sys.exit(
            f"Examine the failed inputs with --json. {report['failures'][0]['error']}"
        )
    t = report["outputs"]["sensor_k"]
    print(
        f"Nominal sensor temperature = {report['nominal']['outputs']['sensor_k']:.4f} K"
    )
    print(f"Mean sensor temperature = {t['mean']:.4f} K")
    print(f"Standard deviation = {t['std_dev']:.4f} K")
    print(f"Standard error of the mean = {t['mean_se']:.6f} K")
    for q in t["quantiles"]:
        print(f"Quantile at {q['probability']:.0%} = {q['value']:.4f} K")
    print(
        f"Fraction at or below {args.limit_k:g} K = {t['limits']['fraction_within']:.2%}"
    )
    print(
        f"Standard error of the fraction = {100 * t['limits']['fraction_se']:.2f} percentage points"
    )
    print(
        f"Mean heat load on the second stage = {report['outputs']['second_w']['mean']:.6f} W"
    )
    print("Rank correlations with sensor temperature")
    for name, c in t["correlations"].items():
        r = c["spearman"]
        print(f"  {name:24} {r:+.3f}" if r is not None else f"  {name:24} undefined")


if __name__ == "__main__":
    main()
