"""Compare the installed ray searches on a triangulated, reflective enclosure."""

import argparse
import json
import os
import platform
import statistics
import subprocess
import time
from pathlib import Path

DIVISIONS = 32
HISTORIES = 32768


def enclosure() -> bytes:
    triangles = []
    for axis in range(3):
        for side in (-1, 1):

            def corner(i: int, j: int, axis=axis, side=side) -> list[float]:
                coordinates = [
                    0.2 * side,
                    0.4 * i / DIVISIONS - 0.2,
                    0.4 * j / DIVISIONS - 0.2,
                ]
                return coordinates[axis:] + coordinates[:axis]

            for i in range(DIVISIONS):
                for j in range(DIVISIONS):
                    a, b = corner(i, j), corner(i + 1, j)
                    c, d = corner(i + 1, j + 1), corner(i, j + 1)
                    triangles.extend([[a, b, c], [a, c, d]])
    model = {
        "rays": HISTORIES,
        "seed": 7103,
        "max_bounces": 32,
        "min_weight": 1e-6,
        "aperture_sampling": {"automatic": False},
        "environment": {"node": "room", "temperature_k": 295},
        "probe": {
            "node": "sensor",
            "temperature_k": 4,
            "absorptance": 1,
            "normal": [0, 0, 1],
            "center_m": [0, 0, 0],
            "shape": {"kind": "disk", "radius_m": 0.01},
        },
        "surfaces": [
            {
                "node": "shield",
                "temperature_k": 65,
                "emissivity": 0.4,
                "specular": 0.3,
                "geometry": {"kind": "triangles", "vertices_m": triangles},
            }
        ],
    }
    return json.dumps(model, separators=(",", ":")).encode()


def benchmark(binary: Path, threads: list[int], *, cwd: Path | None = None) -> bytes:
    """Time both searches and return the report shared by every run."""
    data = enclosure()
    reference = None
    print(
        f"{platform.system()} {platform.machine()}, {12 * DIVISIONS**2} triangles, {HISTORIES} histories"
    )
    for count in threads:
        times = {"rust": [], "embree": []}
        for rep in range(6):
            for backend in reversed(times) if rep % 2 else times:
                env = os.environ | {
                    "HOLDMYDEWAR_RAY_BACKEND": backend,
                    "RAYON_NUM_THREADS": str(count),
                }
                start = time.perf_counter()
                result = subprocess.check_output(
                    [binary, "trace", "-"], input=data, env=env, cwd=cwd
                )
                elapsed = time.perf_counter() - start
                if reference is None:
                    reference = result
                if result != reference:
                    raise ValueError(
                        f"Report mismatch for {backend} with {count} workers"
                    )
                if rep:
                    times[backend].append(elapsed)
        native, embree = (statistics.median(times[key]) for key in ("rust", "embree"))
        print(
            f"{count} workers, median of 5 CLI runs, Rust {native:.4f} s, Embree {embree:.4f} s, {native / embree:.2f}x, identical reports"
        )
    assert reference is not None
    return reference


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--threads", nargs="+", type=int, default=[1, 4])
    args = parser.parse_args()
    benchmark(args.binary.resolve(), args.threads)
