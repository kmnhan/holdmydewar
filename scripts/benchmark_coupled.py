"""Measure run time and memory use for local radiation calculations.

Each timed run includes program startup, data transfer and convergence checks.
On macOS and Linux, the report includes peak resident memory in MiB.
"""

import argparse
import os
import statistics
from functools import partial

from benchmark_runner import run
from check_radiation import study, tip, vm230
from radiation_references import aperture_integrals, aperture_reference


def strip_case(zones=0, center=0.09, stress=False):
    # A single uniform confirmation on exactly the same mesh in each case.
    m = study(center, grid=(40, 2, 1))
    m["options"].update(max_levels=2, required_passes=1, temperature_tolerance_k=0.001)
    if not zones:
        settings = m["radiation"]["sampling"]
        settings["profile"] = True
        if stress:
            settings.update(
                method="rays", rays=524288, max_rays=524288, temperature_se_k=2e-4
            )
        return "coupled", m
    del m["radiation"]
    net = m["network"]
    net["links"] = []
    body = m["meshes"][0]
    top = body["patches"].pop()["triangles"]
    groups = [[] for _ in range(zones)]
    for f in top:
        x = sum(body["vertices_m"][j][0] for j in f) / 3
        groups[int(zones * x / 0.1)].append(f)
    for j, tri in enumerate(groups):
        node = f"zone{j}"
        net["nodes"].append(dict(name=node, initial_k=4.2))
        body["patches"].append(dict(node=node, kind="surface", triangles=tri))
        a, _ = aperture_integrals(
            center, left=j * 0.1 / zones, right=(j + 1) * 0.1 / zones
        )
        for end, area in [("room", a), ("mask", 0.002 / zones - a)]:
            net["links"].append(
                {
                    "name": f"{node}-{end}",
                    "from": node,
                    "to": end,
                    "law": dict(
                        kind="effective_radiation", exchange_area_m2=0.25 * area
                    ),
                }
            )
    return "contacts", m


def cavity(compact, seed=173):
    # Multiple partially absorbing returns. A prescribed thermal mesh
    # isolates the memory/time cost of storing all return locations.
    m = vm230(6, 5, 16384, seed)
    m["radiation"]["sampling"].update(profile=True, compact_reflections=compact)
    return "coupled", m


def bench(name, case, repetitions, *, details=False, tip_limit_mk=0.1):
    run(*case)
    times, rss, profiles = [], [], []
    for _ in range(repetitions):
        elapsed, peak, r = run(*case)
        times.append(elapsed)
        if peak is not None:
            rss.append(peak)
        rad = r.get("radiation", {})
        profiles.append(rad.get("profile", {}))
    info = rad.get("sampling", {})
    cells = r["levels"][-1]["tetrahedra"]
    iterations = sum(x["material_iterations"] for x in r["levels"])
    if "strip" in r["parts"]:
        value = tip(r["fields"]["strip"])
        error = 1000 * (value - aperture_reference(0.09)[2])
        result = f"Mean tip {value:.8f} K, error {error:+.6f} mK"
        if tip_limit_mk is not None:
            assert abs(error) < tip_limit_mk
        if rad.get("method") == "rays":
            assert info["deposits"] == 1048576
            assert info["validation_solves"] == 8
        assert r["converged"], (r["stop_reason"], r["levels"][-1]["change"])
    else:
        s = rad["surfaces"]["inner.face"]
        value = s["net_w"] / s["area_m2"]
        result = f"Mean inner flux {value:.7f} W/m²"
        assert abs(rad["imbalance_w"]) < 1e-6
    median = statistics.median(times)
    memory = f"{statistics.median(rss):.1f} MiB" if rss else "unavailable"
    print(
        f"{name:19s} {median:8.4f} s  {memory:>12}  {cells:6d} cells  {r['stop_reason']}\n"
        f"  {result}",
        flush=True,
    )
    if details:
        print(f"  {iterations} material iterations")
    if details and profiles[0]:
        p = {k: statistics.median(row[k] for row in profiles) for k in profiles[0]}
        print("  " + "  ".join(f"{k}={v:.5g}" for k, v in p.items()))
        print(
            f"  {info['histories']} histories, {info['deposits']} deposits, {info['merged_returns']} returns merged"
        )
    return median, value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--repeat",
        type=int,
        default=3,
        help="Set the number of timed runs. The default is %(default)s.",
    )
    parser.add_argument(
        "--full",
        action="store_true",
        help="Include the large ray sample and the reflective shell cases.",
    )
    parser.add_argument(
        "--details",
        action="store_true",
        help="Include the iteration counts, calculation times and ray statistics.",
    )
    args = parser.parse_args()
    if args.repeat < 1:
        parser.error("--repeat must be positive")
    print(f"Worker threads = {os.environ.get('RAYON_NUM_THREADS', 'auto')}")
    print(f"Timed runs per case = {args.repeat} after one warm-up run.")
    print("The results give the median time and median peak memory.")
    compare = partial(bench, repetitions=args.repeat, details=args.details)
    compare("One uniform patch", strip_case(1), tip_limit_mk=None)
    zoned, _ = compare("40 uniform patches", strip_case(40))
    local, _ = compare("Local quadrature", strip_case())
    print(f"Time ratio (40 patches / quadrature) = {zoned / local:.2f}")
    if args.full:
        compare("Local rays", strip_case(stress=True), tip_limit_mk=1.0)
        full, a = compare("Shells, all hits", cavity(False))
        small, b = compare("Shells, compact", cavity(True))
        assert abs(a - b) < 0.1
        print(f"Time ratio (all hits / compact) = {full / small:.2f}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable numerical checks")
    main()
