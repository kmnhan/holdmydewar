"""Calculate the temperature of a strip in contact with a 4 K bath.

The heater supplies 10 mW at one end. Each row shows the heater temperature
and the heat flow to the bath after a mesh calculation.
"""

import argparse
import math
from itertools import permutations
from pathlib import Path

import holdmydewar as hmd
from _example_args import positive_number


def strip(
    length=0.100,
    width=0.020,
    thickness=0.001,
    k=100.0,
    h=100.0,
    power=0.010,
    grid=(10, 2, 1),
):
    """Create a strip with an isothermal heater. Use SI units for the inputs."""
    if not all(math.isfinite(x) and x > 0 for x in (length, width, thickness)):
        raise ValueError("Specify positive, finite strip dimensions in meters.")
    nx, ny, nz = grid
    dx, dy, dz = 1, nx + 1, (nx + 1) * (ny + 1)
    vertices = [
        [length * i / nx, width * j / ny, thickness * z / nz]
        for z in range(nz + 1)
        for j in range(ny + 1)
        for i in range(nx + 1)
    ]
    cells, joint = [], []
    for z in range(nz):
        for j in range(ny):
            for i in range(nx):
                a = i + dy * j + dz * z
                for u, v, w in permutations((dx, dy, dz)):
                    cells.append([a, a + u, a + u + v, a + u + v + w])
                if z == 0:
                    joint.extend([[a, a + dx, a + dx + dy], [a, a + dy, a + dx + dy]])
    part = dict(
        name="strip",
        material=dict(kind="constant", k_w_mk=k),
        vertices_m=vertices,
        tetrahedra=cells,
        ports=[dict(node="heater", vertices=list(range(0, len(vertices), dy)))],
        patches=[dict(node="underside", kind="surface", triangles=joint)],
    )
    return {
        "network": {
            "nodes": [
                dict(name="heater", initial_k=4.2, power_w=power),
                dict(name="bath", fixed_k=4.0),
            ]
        },
        "meshes": [part],
        "contacts": [
            {
                "name": "joint",
                "from": dict(mesh="strip", patch="underside"),
                "to": dict(node="bath"),
                "h_w_m2k": h,
            }
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--length-mm",
        type=positive_number,
        default=100,
        metavar="L",
        help="Set the strip length in mm. The contact covers the full length. The default is %(default)s mm.",
    )
    parser.add_argument(
        "--tolerance-mk",
        type=positive_number,
        default=1.0,
        metavar="T",
        help="Set the temperature tolerance for mesh refinement in mK. The default is %(default)s mK.",
    )
    parser.add_argument(
        "--vtk",
        type=Path,
        metavar="FILE",
        help="Save the final temperature and heat flux fields in VTK format.",
    )
    args = parser.parse_args()
    study = strip(length=args.length_mm * 1e-3)
    study["options"] = dict(
        temperature_tolerance_k=args.tolerance_mk * 1e-3,
        include_fields=bool(args.vtk),
    )
    try:
        report = hmd.contacts(study, require_converged=False)
    except (ValueError, OSError) as error:
        parser.error(str(error))
    print(
        f"{'Cells':>7}  {'Contact faces':>13}  {'Heater (K)':>12}"
        f"  {'Max. change (mK)':>16}  {'Bath (mW)':>12}"
    )
    for level in report["levels"]:
        change = level["change"]
        delta = f"{change['temperature_k'] * 1000:.5f}" if change else "—"
        print(
            f"{level['tetrahedra']:7d}  {level['contact_triangles']:13d}"
            f"  {level['temperatures_k']['heater']:12.7f}  {delta:>16}"
            f"  {level['contact_heat_w']['joint'] * 1000:12.6f}"
        )
    if not report["converged"]:
        raise SystemExit(
            f"Refinement stopped before convergence ({report['stop_reason']}). "
            "Examine the mesh limits in docs/contacts.md."
        )
    part = report["parts"]["strip"]
    print("\nThe mesh meets the temperature and power tolerances.")
    print(
        f"Strip temperature range  {part['minimum_k']:.7f} K to {part['maximum_k']:.7f} K"
    )
    if args.vtk:
        field = report["fields"]["strip"]
        try:
            hmd.write_vtk(args.vtk, field["mesh"], field)
        except OSError as error:
            parser.error(str(error))


if __name__ == "__main__":
    main()
