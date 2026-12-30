"""Compare the radiation load through apertures with independent reference values.

The pinhole test uses 64 seeds with and without guidance. The complete study
also checks narrow gaps, offset openings and reflections.
"""

import argparse
import json
import math
import sys
from pathlib import Path
from statistics import fmean, stdev
from time import perf_counter

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
import holdmydewar as hmd  # noqa: E402


def example(name):
    return json.loads((ROOT / "examples" / f"{name}.json").read_text())


def disks(r, a, h):
    """Coaxial view factor. Avoid cancellation at long distances."""
    s = r * r + a * a + h * h
    return 2 * a * a / (s + math.sqrt(s * s - 4 * r * r * a * a))


def offset_disks(r, a, h, x, n):
    """Integrate the off-axis differential element to disk factor by reciprocity."""

    def point(u, v):
        z = r * r - u * u - v * v - h * h
        d = math.hypot(z, 2 * r * h)
        if z > 0:
            return (1 + z / d) * 0.5
        return 2 * (r * h) ** 2 / (d * (d - z))

    # Equal-area radial coordinate with Simpson weights, periodic azimuth.
    unit = [(math.cos(math.tau * i / n), math.sin(math.tau * i / n)) for i in range(n)]
    total = 0.0
    for j in range(n + 1):
        rho = a * math.sqrt(j / n)
        weight = 1 if j in (0, n) else (4 if j % 2 else 2)
        total += weight * fmean(point(x + rho * u, rho * v) for u, v in unit)
    return (a / r) ** 2 * total / (3 * n)


def plate(r, a, h, x=0.0):
    model = example("pinhole")
    model["probe"]["shape"]["radius_m"] = r
    screen = model["surfaces"][0]["geometry"]
    screen["center_m"][2] = h
    screen["holes"][0].update(shape=dict(kind="disk", radius_m=a), offset_m=[x, 0])
    return model


def three_disks(radius, distance):
    """Three angular disks 120 degrees apart with a tiny common view."""
    model = example("pinhole")
    model["probe"]["shape"]["radius_m"] = 1e-10
    model["surfaces"] = []
    for i in range(3):
        angle = math.tau * i / 3
        z = (i + 1) / 3
        screen = plate(1e-10, radius * z, z)["surfaces"][0]
        screen["geometry"]["center_m"][:2] = [
            distance * z * math.cos(angle),
            distance * z * math.sin(angle),
        ]
        model["surfaces"].append(screen)

    # Independent of the circular-segment reference in tests/apertures.rs.
    # At each azimuth, solve for the limiting polar slope t at the edge
    # of the most distant disk. The integrated cosine factor is sin²(theta).
    gap = (radius - distance) * (radius + distance)

    def integral(n):
        total = 0.0
        for i in range(n + 1):
            u = distance * math.cos(math.pi * i / (3 * n))
            t = gap / (math.sqrt(u * u + gap) + u)
            weight = 1 if i in (0, n) else (4 if i % 2 else 2)
            total += weight * t * t / (1 + t * t)
        return total / (3 * n)

    ref = integral(1024)
    assert math.isclose(ref, integral(512), rel_tol=1e-10)
    return model, ref


def measure(label, model, seeds, rays, reference=None, *, power=False, baseline=False):
    values = []
    errors = []
    start = perf_counter()
    for seed in seeds:
        result = hmd.trace(dict(model, seed=seed, rays=rays))
        if power:
            values.append(result["net_absorbed_w"])
            errors.append(result["net_absorbed_se_w"])
        else:
            room = result["sources"]["room"]
            values.append(room["view_factor"])
            errors.append(room["view_factor_se"])
        closure = math.fsum(row["weight"] for row in result["sources"].values())
        assert abs(closure + result["unresolved_weight"] - 1) < 1e-11
        if values[-1] == 0.0 and reference:
            assert result["unseen_net_upper_95_w"] > 0.0
    elapsed = perf_counter() - start
    mean = fmean(values)
    scatter = stdev(values)
    rms = math.sqrt(fmean(se * se for se in errors))
    pooled = rms / math.sqrt(len(values))
    misses = values.count(0.0)
    print(
        f"{label:24} {mean:16.10g} {scatter:10.3g} {rms:10.3g} {misses:6} {elapsed:9.2f}"
    )
    if reference is not None and not baseline:
        # Check the pooled error and also require an informative resolution
        # on every seed. A noisy or zero estimate cannot pass by inflating SE.
        assert abs(mean - reference) <= 5 * pooled + 1e-12 * reference, (
            label,
            mean,
            reference,
            pooled,
        )
        assert max(abs(v / reference - 1.0) for v in values) < 0.12, label
        assert 0.5 * rms < scatter < 1.6 * rms, label
    return mean, pooled


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--full",
        action="store_true",
        help="Include thin gaps, three stops, offset disks and reflections.",
    )
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run without -O to enable numerical checks")
    model = example("pinhole")
    heat = 5.670374419e-8 * math.pi * 1e-6 * (295**4 - 4**4) * disks(0.001, 0.001, 0.5)
    print(f"Analytical pinhole load = {heat:.12g} W")
    print("W indicates net power in watts. F indicates the view factor.")
    print(
        "SD is the standard deviation across seeds. RMS SE is the root mean square of the standard errors."
    )
    print(
        f"{'Case':24} {'Mean':>16} {'SD':>10} {'RMS SE':>10} {'Zeros':>6} {'Time (s)':>9}"
    )
    plain = dict(model, aperture_sampling=dict(max_guided_legs=0))
    measure(
        "Pinhole, cosine (W)", plain, range(64), 100000, heat, power=True, baseline=True
    )
    measure("Pinhole, guided (W)", model, range(64), 100000, heat, power=True)
    seeds = range(551100, 551164)
    r, a = 0.1, 1e-5
    for factor in (0.001, 0.1, 1, 4, 10, 20, 100, 1000, 10000):
        h = a * factor
        measure(
            f"Gap/radius {factor:g} (F)", plate(r, a, h), seeds, 16384, disks(r, a, h)
        )
    model = plate(r, a, 0.1)
    model["surfaces"].extend(plate(r, a, 0.2)["surfaces"])
    measure("Two pinholes (F)", model, seeds, 16384, (a / r) ** 2 * disks(a, a, 0.1))
    if args.full:
        outer, inner = 0.01, 0.01 - 1e-8
        ring = plate(0.001, outer, 0.5)
        ring["surfaces"].append(
            dict(
                node="plug",
                emissivity=1,
                temperature_k=4,
                geometry=dict(
                    kind="panel",
                    normal=[0, 0, 1],
                    center_m=[0, 0, 0.5],
                    boundary=dict(kind="disk", radius_m=inner),
                ),
            )
        )
        ref = disks(0.001, outer, 0.5) - disks(0.001, inner, 0.5)
        measure("Plug clearance (F)", ring, seeds, 32768, ref)
        stack, ref = three_disks(0.01, 0.01 - 1e-6)
        measure("Three disks (F)", stack, seeds, 65536, ref)
        for factor in (1.0004, 1.001):
            x = r * factor
            h = a * 5
            ref = offset_disks(r, a, h, x, 128)
            assert math.isclose(ref, offset_disks(r, a, h, x, 64), rel_tol=1e-10)
            measure(
                f"Offset/R {factor} (F)",
                plate(r, a, h, x),
                range(7700200, 7700328),
                1048576,
                ref,
            )
        bench = example("aperture")
        plain = dict(bench, aperture_sampling=dict(max_guided_legs=0))
        base, base_se = measure(
            "Reflective, cosine (W)", plain, range(3334, 3382), 131072, power=True
        )
        guided, guided_se = measure(
            "Reflective, guided (W)", bench, range(3334, 3382), 16384, power=True
        )
        assert abs(base - guided) < 5 * math.hypot(base_se, guided_se)
        assert guided_se < base_se
    print("All numerical checks passed.")


if __name__ == "__main__":
    main()
