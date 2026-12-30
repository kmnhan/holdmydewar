"""Calculate the center temperature of a shield between two 45 K supports.

The CSV output gives the center temperature and the heat load at each end.
The example compares uniform and temperature-dependent heat fluxes.
Kurpiers (2019) gives the wall thickness and the default spans.
See docs/validation.md for the model assumptions and results.
"""

import argparse
import math

import holdmydewar as hmd
from _example_args import positive_number

SIGMA = 5.670374419e-8


def build(
    length_m: float,
    segments: int,
    *,
    thickness_m: float = 0.003,
    flux_w_m2: float = 3.0,
    perimeter_m: float = 1.0,
    sink_k: float = 45.0,
    room_k: float = 295.0,
    rrr: int = 150,
    uniform: bool = False,
) -> hmd.Model:
    """Create a network for a thin shield. Set uniform=True for a constant heat flux."""
    if not isinstance(segments, int) or segments < 2:
        raise ValueError("Specify at least two axial segments.")
    inputs = (length_m, thickness_m, perimeter_m, sink_k, room_k)
    if not all(math.isfinite(x) and x > 0 for x in inputs):
        raise ValueError("Specify positive, finite dimensions and temperatures.")
    if not math.isfinite(flux_w_m2) or flux_w_m2 < 0:
        raise ValueError("Specify a finite heat flux of zero or more.")
    dx = length_m / segments
    axial = {
        "kind": "solid",
        "geometry": {
            "kind": "rod",
            "area_m2": perimeter_m * thickness_m,
            "length_m": dx,
        },
        "material": {"kind": "ofhc", "rrr": rrr},
    }
    nodes = [] if uniform else [{"name": "room", "fixed_k": room_k}]
    links = []
    for i in range(segments + 1):
        # Share each segment's incident heat equally between its endpoints.
        end = i in (0, segments)
        power = flux_w_m2 * perimeter_m * dx * (0.5 if end else 1.0)
        node = {"name": str(i), "fixed_k" if end else "initial_k": sink_k}
        if uniform:
            node["power_w"] = power
        elif power:
            links.append(
                {
                    "name": f"blanket and supports {i}",
                    "from": "room",
                    "to": str(i),
                    "law": {
                        "kind": "effective_radiation",
                        "exchange_area_m2": power / (SIGMA * room_k**4),
                    },
                }
            )
        nodes.append(node)
        if i:
            links.append(
                {"name": f"section {i}", "from": str(i - 1), "to": str(i), "law": axial}
            )
    return {"nodes": nodes, "links": links}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--span-m",
        nargs="+",
        type=positive_number,
        default=[10, 15],
        metavar="L",
        help="Specify one or more distances between supports in m. The defaults are 10 m and 15 m.",
    )
    args = parser.parse_args()
    grid = [
        (span, n, fixed)
        for span in args.span_m
        for n in (16, 32, 64)
        for fixed in (True, False)
    ]
    try:
        runs = hmd.batch([build(span, n, uniform=fixed) for span, n, fixed in grid])
    except (ValueError, OSError) as error:
        parser.error(str(error))
    print("span_m,segments,load,center_k,left_w,right_w")
    for (span, n, fixed), result in zip(grid, runs, strict=True):
        nodes = result["nodes"]
        law = "uniform" if fixed else "temperature-dependent"
        print(
            f"{span},{n},{law},{nodes[str(n // 2)]['temperature_k']:.6f},"
            f"{nodes['0']['load_w']:.6f},{nodes[str(n)]['load_w']:.6f}"
        )


if __name__ == "__main__":
    main()
