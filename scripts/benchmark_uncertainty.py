"""Measure the median run time for uncertainty calculations in a release build."""

import argparse
import json
import os
import sys
from statistics import median

from benchmark_runner import ROOT, run

sys.path.insert(0, str(ROOT / "python"))
from temperature_limits import study as cooler_study


def cases():
    heater = json.loads((ROOT / "examples/uncertainty.json").read_text())
    heater["samples"] = 131072
    yield "Heater", heater
    yield "Two-stage cooler", cooler_study(samples=32768)
    contacts = json.loads((ROOT / "examples/contacts.json").read_text())
    yield (
        "Refined joint",
        dict(
            model={"contacts": contacts},
            parameters=[
                dict(
                    name="h",
                    path=["contacts", "joint", "h_w_m2k"],
                    distribution=dict(kind="log_uniform", min=100, max=400),
                )
            ],
            outputs=[
                dict(
                    name="heater_k",
                    path=["solution", "nodes", "heater", "temperature_k"],
                )
            ],
            seed=42,
            samples=256,
            replicates=8,
        ),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--repeat", type=int, default=5, help="Timed runs after one warm-up run."
    )
    args = parser.parse_args()
    if args.repeat < 1:
        parser.error("Specify at least one timed run.")
    print(f"Worker threads = {os.environ.get('RAYON_NUM_THREADS', 'auto')}")
    print(
        f"{'Model':18} {'Samples':>9} {'Time (ms)':>12} {'Samples/s':>12} {'Peak (MiB)':>12}"
    )
    for name, model in cases():
        times, peaks = [], []
        _, _, reference = run("uncertainty", model)
        n = model["samples"]
        if reference["solved"] != n or "error" in reference["nominal"]:
            raise ValueError(f"{name} did not solve every case")
        for _ in range(args.repeat):
            elapsed, peak, result = run("uncertainty", model)
            if result != reference:
                raise ValueError(f"{name} results changed between runs")
            times.append(elapsed)
            if peak is not None:
                peaks.append(peak)
        runtime = median(times)
        memory = f"{median(peaks):.1f}" if peaks else "-"
        print(
            f"{name:18} {n:9d} {1000 * runtime:12.2f} {n / runtime:12.0f} {memory:>12}",
            flush=True,
        )


if __name__ == "__main__":
    main()
