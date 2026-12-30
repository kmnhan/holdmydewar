"""Convert a Gmsh volume mesh with named surfaces to holdmydewar JSON.

The mesh must contain one homogeneous part with linear tetrahedra.
Use the physical surface names to specify the ports and patches.
"""

import argparse
import json
import sys
from contextlib import redirect_stdout
from pathlib import Path

try:
    import meshio
    import numpy as np
except ModuleNotFoundError as error:
    if __name__ == "__main__" and error.name in {"numpy", "meshio"}:
        sys.exit("Install the mesh importer with uv add 'holdmydewar[mesh]'.")
    raise


def convert(mesh, *, scale_m, ports, name, material, patches=()):
    if not (np.isfinite(scale_m) and scale_m > 0):
        raise ValueError("scale_m must be a positive number of metres per file unit")
    names = [*ports, *patches]
    if len(names) < 2 or len(set(names)) < len(names):
        raise ValueError("choose at least two distinct physical surfaces")
    for c in mesh.cells:
        if c.dim >= 2 and c.type not in {"triangle", "tetra"}:
            raise ValueError(
                f"expected linear triangles and tetrahedra, found {c.type}"
            )
    tets = mesh.get_cells_type("tetra")
    faces = mesh.get_cells_type("triangle")
    if not len(tets) or not len(faces) or "gmsh:physical" not in mesh.cell_data:
        raise ValueError(
            "export a physical volume and named physical triangle surfaces"
        )
    if len(np.unique(mesh.get_cell_data("gmsh:physical", "tetra"))) != 1:
        raise ValueError("export one homogeneous physical volume per file")
    tags = mesh.get_cell_data("gmsh:physical", "triangle")
    surfaces = {k: tag for k, (tag, dim) in mesh.field_data.items() if dim == 2}
    # Gmsh may also export construction nodes not used in the selected volume.
    used = np.unique(tets)
    index = np.full(len(mesh.points), -1, dtype=np.int64)
    index[used] = np.arange(len(used))
    terminals = []
    fluxes = []
    seen = set()
    for port in names:
        if port not in surfaces:
            raise ValueError(
                f"unknown surface {port!r}. Available surfaces {sorted(surfaces)}"
            )
        triangles = index[faces[tags == surfaces[port]]]
        if not len(triangles) or np.min(triangles) < 0:
            raise ValueError(f"{port} is empty or includes vertices outside the volume")
        if port in patches:
            fluxes.append(dict(kind="surface", node=port, triangles=triangles.tolist()))
            continue
        vertices = np.unique(triangles)
        if seen.intersection(vertices):
            raise ValueError(f"{port} shares vertices with another isothermal terminal")
        seen.update(vertices)
        terminals.append(dict(node=port, vertices=vertices.tolist()))
    model = dict(
        name=name,
        vertices_m=(mesh.points[used] * scale_m).tolist(),
        tetrahedra=index[tets].tolist(),
        material=material,
        ports=terminals,
    )
    if fluxes:
        model["patches"] = fluxes
    return model


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mesh", type=Path, help="Read the Gmsh .msh file.")
    parser.add_argument(
        "--scale-m",
        type=float,
        required=True,
        help="Specify meters per file unit. For millimeters, use 0.001.",
    )
    parser.add_argument(
        "--ports",
        default=[],
        nargs="+",
        help="List the isothermal surfaces. Put the reference port first.",
    )
    parser.add_argument(
        "--patches",
        default=[],
        nargs="+",
        help="List the surfaces with uniform heat flux. Without ports, the first patch is the reference.",
    )
    parser.add_argument(
        "--material",
        type=json.loads,
        required=True,
        help="Specify the conductivity model as a JSON object.",
    )
    parser.add_argument(
        "--name",
        help="Set the part name. The default is the file name without its extension.",
    )
    args = parser.parse_args()
    try:
        with redirect_stdout(sys.stderr):
            mesh = meshio.read(args.mesh, file_format="gmsh")
        model = convert(
            mesh,
            name=args.name or args.mesh.stem,
            ports=args.ports,
            patches=args.patches,
            scale_m=args.scale_m,
            material=args.material,
        )
        print(json.dumps(model, allow_nan=False, separators=(",", ":")))
    except (OSError, ValueError, KeyError, meshio.ReadError) as e:
        parser.error(str(e))


if __name__ == "__main__":
    main()
