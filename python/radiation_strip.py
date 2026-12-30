"""Calculate the tip temperature of a strip below a square aperture.

The aperture admits radiation from a 300 K room. The strip has a 4 K mount.
All positions are distances from the mount along the strip.
"""

import argparse
import math
from pathlib import Path

import holdmydewar as hmd
from _example_args import finite_number
from contact_strip import strip


def study(center=0.010, method="auto", grid=(20, 2, 1)):
    """Create a strip model with the aperture center at the specified distance in meters."""
    nx, ny, nz = grid
    mesh = strip(grid=grid)["meshes"][0]
    mesh["ports"] = []
    dy, dz = nx + 1, (nx + 1) * (ny + 1)

    def quad(i, u, v):
        return [[i, i + u, i + u + v], [i, i + v, i + u + v]]

    joint = [
        f for z in range(nz) for y in range(ny) for f in quad(z * dz + y * dy, dy, dz)
    ]
    top = [
        f
        for y in range(ny)
        for x in range(nx)
        for f in quad(nz * dz + y * dy + x, 1, dy)
    ]
    mesh["patches"] = [
        dict(node="joint", kind="surface", triangles=joint),
        dict(node="exposed", kind="surface", triangles=top),
    ]
    screen = dict(
        kind="panel",
        center_m=[center, 0.01, 0.006],
        normal=[0, 0, -1],
        x_axis=[1, 0, 0],
        holes=[dict(shape=dict(kind="rectangle", width_m=0.01, height_m=0.01))],
    )
    return {
        "network": {
            "nodes": [
                dict(name="room", fixed_k=300),
                dict(name="mask", fixed_k=4),
                dict(name="bath", fixed_k=4),
            ]
        },
        "meshes": [mesh],
        "contacts": [
            {
                "name": "mount",
                "from": dict(mesh="strip", patch="joint"),
                "to": dict(node="bath"),
                "h_w_m2k": 10000,
            }
        ],
        "radiation": {
            "environment": dict(node="room"),
            "reservoirs": [dict(node="mask", geometry=screen)],
            "surfaces": [dict(mesh="strip", patch="exposed", emissivity=0.25)],
            "sampling": dict(method=method, seed=41),
        },
        "options": dict(include_fields=True, max_levels=6),
    }


def tip(field):
    """Return the area mean temperature in K at the free end of the strip."""
    mesh, temp = field["mesh"], field["temperature_k"]
    xyz = mesh["vertices_m"]
    length = max(v[0] for v in xyz)
    area = total = 0.0
    for tet in mesh["tetrahedra"]:
        face = [v for v in tet if xyz[v][0] == length]
        if len(face) == 3:
            (_, y, z), (_, u, v), (_, a, b) = (xyz[i] for i in face)
            ar = abs((u - y) * (b - z) - (v - z) * (a - y)) / 2
            area += ar
            total += ar * sum(temp[i] for i in face) / 3
    if not math.isclose(area, 0.02 * 0.001):
        raise ValueError("unexpected strip end area")
    return total / area


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--center-mm",
        type=finite_number,
        default=10,
        metavar="X",
        help="Set the aperture center in mm from the mount. The default is %(default)s mm.",
    )
    parser.add_argument(
        "--method",
        choices=("auto", "rays", "quadrature"),
        default="auto",
        help="Select the radiation method. The default uses quadrature for this model.",
    )
    parser.add_argument(
        "--vtk",
        type=Path,
        metavar="FILE",
        help="Save the temperature and conductive heat flux in VTK format.",
    )
    parser.add_argument(
        "--surface-vtk",
        type=Path,
        metavar="FILE",
        help="Save the surface temperature and radiation flux in VTK format.",
    )
    args = parser.parse_args()
    if (
        args.vtk
        and args.surface_vtk
        and args.vtk.resolve() == args.surface_vtk.resolve()
    ):
        parser.error("Use separate files for the volume and surface fields.")
    try:
        result = hmd.coupled(
            study(args.center_mm / 1000, args.method), require_converged=False
        )
    except (ValueError, OSError) as error:
        parser.error(str(error))
    surface = result["radiation"]["surfaces"]["strip.exposed"]
    field = result["fields"]["strip"]
    print(f"Radiation method      {result['radiation']['method']}")
    print(f"Aperture position     {args.center_mm:.3f} mm")
    print(f"Net heat input        {1000 * surface['net_w']:.6f} mW")
    center = surface["heating_centroid_m"]
    if center is not None:
        print(f"Center of heat input  {1000 * center[0]:.6f} mm")
    print(f"Mean tip temperature  {tip(field):.8f} K")
    if not result["converged"]:
        raise SystemExit(
            f"Calculation stopped before convergence ({result['stop_reason']}). "
            f"{result['radiation']['diagnostic']}"
        )
    try:
        if args.vtk:
            hmd.write_vtk(args.vtk, field["mesh"], field)
        if args.surface_vtk:
            hmd.write_radiation_vtk(args.surface_vtk, result, "strip", "exposed")
    except OSError as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
