"""Calculate the heat load and temperature range of a bar on a cold plate.

The bar generates heat throughout its volume. One end receives radiation
through a circular aperture. A clamp connects the other end to the plate.
"""

import argparse
import itertools
import json
from pathlib import Path

import holdmydewar as hmd
from _example_args import EXAMPLES, finite_number, ray_count


def bar(refinement: int = 1) -> hmd.Model:
    """Create a mesh for a bar with dimensions of 100 mm × 20 mm × 50 mm."""
    if refinement < 1:
        raise ValueError("refinement must be a positive integer")
    nx, ny, nz = 10 * refinement, 2 * refinement, 5 * refinement
    dx, dy, dz = 1, nx + 1, (nx + 1) * (ny + 1)
    h = 0.1 / nx
    vertices = [
        [i * h, (j - ny / 2) * h, (k - nz / 2) * h]
        for k in range(nz + 1)
        for j in range(ny + 1)
        for i in range(nx + 1)
    ]
    tets, front = [], []
    for k in range(nz):
        for j in range(ny):
            start = j * dy + k * dz
            for i in range(nx):
                a = start + i
                for u, v, w in itertools.permutations((dx, dy, dz)):
                    tets.append([a, a + u, a + u + v, a + u + v + w])
            b = start + nx
            front.extend([[b, b + dy, b + dy + dz], [b, b + dz, b + dy + dz]])
    return dict(
        name="bar",
        vertices_m=vertices,
        tetrahedra=tets,
        material=dict(kind="power", k_ref_w_mk=4, t_ref_k=10, exponent=1),
        ports=[dict(node="plate", vertices=list(range(0, len(vertices), dy)))],
        patches=[
            dict(kind="surface", node="face", triangles=front),
            dict(kind="volume", node="body"),
        ],
    )


def run(*, csv=None, rays=100_000, refinement=2, power_w=0.010):
    """Return the network solution, bar mesh, temperature field and radiation result."""
    model = json.loads((EXAMPLES / "base_temperatures.json").read_text())
    if csv:
        model["load_maps"] = [hmd.load_map_csv(csv, ["first", "second"])]
    mesh = bar(refinement)
    part = hmd.reduce_mesh(mesh)
    ray_face = hmd.surface_geometries(mesh)["face"]

    # The network uses the exchange areas at the calculated temperatures.
    optics = hmd.trace(
        dict(
            rays=rays,
            seed=211,
            probe=dict(
                node="face", temperature_k=4, absorptance=0.18, geometry=ray_face
            ),
            environment=dict(node="ambient", temperature_k=295),
            surfaces=[
                dict(
                    node="shield",
                    temperature_k=40,
                    emissivity=1,
                    geometry=dict(
                        kind="panel",
                        center_m=[0.2, 0, 0],
                        normal=[-1, 0, 0],
                        holes=[dict(shape=dict(kind="disk", radius_m=0.015))],
                    ),
                )
            ],
        )
    )
    model["nodes"].extend(
        [
            dict(name="face", initial_k=5),
            dict(name="body", initial_k=5, power_w=power_w),
        ]
    )
    model["solids"] = [part["solid"]]
    model["links"].extend(optics["links"])
    solved = hmd.solve(model)
    field = hmd.field_from_solution(mesh, solved)
    return solved, mesh, field, optics


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--csv",
        type=Path,
        metavar="FILE",
        help="Read the load map columns first_w,second_w,first_k,second_k.",
    )
    p.add_argument(
        "--vtk",
        type=Path,
        metavar="FILE",
        help="Save the temperature and heat flux fields in VTK format.",
    )
    p.add_argument(
        "--refinement",
        type=int,
        default=2,
        metavar="N",
        help="Set the number of mesh divisions per cm. The default is %(default)s.",
    )
    p.add_argument(
        "--rays",
        type=ray_count,
        default=100_000,
        metavar="N",
        help="Specify two or more ray histories. The default is %(default)s.",
    )
    p.add_argument(
        "--power-w",
        type=finite_number,
        default=0.010,
        metavar="P",
        help="Set the total internal heat input in W. The default is %(default)s W.",
    )
    args = p.parse_args()
    if args.refinement < 1:
        p.error("--refinement must be a positive integer.")
    try:
        solved, mesh, field, optics = run(
            csv=args.csv,
            rays=args.rays,
            refinement=args.refinement,
            power_w=args.power_w,
        )
        if args.vtk:
            if args.csv and args.csv.resolve() == args.vtk.resolve():
                p.error("Use a different file for the output.")
            hmd.write_vtk(args.vtk, mesh, field)
    except (ValueError, OSError) as e:
        p.error(str(e))
    print(f"{'Node':14} {'Temperature (K)':>16} {'Heat removal (W)':>18}")
    for name in ("first", "second", "shield", "plate", "sensor"):
        state = solved["nodes"][name]
        removed = f"{state['removed_w']:.7f}" if name in {"first", "second"} else "—"
        print(f"{name:14} {state['temperature_k']:16.5f} {removed:>18}")
    q = field["port_heat_w"]
    temps = field["temperature_k"]
    print(
        f"\nRoom view factor         {optics['sources']['ambient']['view_factor']:.5f}"
    )
    print(f"Radiation at end face    {q['face'] * 1e3:.4f} mW")
    print(f"Internal heat input      {q['body'] * 1e3:.4f} mW")
    print(f"Load on plate from bar   {-q['plate'] * 1e3:.4f} mW")
    print(f"\nMean bar temperature     {field['volume_mean_k']:.5f} K")
    print(f"Bar temperature range    {min(temps):.5f} K to {max(temps):.5f} K")
    print(f"\nMaximum node residual    {solved['max_residual_w']:.2e} W")
    print(f"Bar imbalance            {field['imbalance_w']:.2e} W")


if __name__ == "__main__":
    main()
