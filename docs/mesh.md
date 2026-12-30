# Heat conduction in solids

A single temperature can describe a cold plate if the temperature differences across it are small enough for your design. To find the warmest point or the heat flux near a joint, calculate the temperature distribution.

The finite element method divides a solid into small elements. In holdmydewar, each element is a tetrahedron with four vertices. The vertices and elements form a mesh. The calculation gives a temperature at each vertex and a heat flux in each element.

Use one homogeneous, isotropic material per mesh. For parts with different materials, connect the meshes with [thermal contacts](contacts.md).

| Task | Command |
|---|---|
| Use a part in a [thermal network](physics.md) | `reduce` |
| Calculate temperature and heat flux in the part | `field` |
| Use a surface patch in a [radiation scene](rays.md) | `surfaces` |
| Calculate heat flow along a [joint](contacts.md) | `contacts` |
| Calculate [radiation at local surface temperatures](coupled.md) | `coupled` |

## Start with the reference bar

The [reference bar](../examples/bar.json) is 100 mm long. Its cross section is 20 mm × 50 mm. Each end face has a uniform temperature. The other faces have no heat input.

```sh
holdmydewar reduce examples/bar.json
```

| Result field | Expected value | Check |
|---|---:|---|
| `volume_m3` | 0.0001 m³ | Cross section × length |
| `solid.shape_m[0][0]` | 0.010 m | Cross section ÷ length |

The `solid` object contains the shape factors for the network. The first port is the reference. Each other port has a corresponding row and column in `shape_m`. You can use the same shape factors with another scalar conductivity.

## Recover temperatures and heat flux

1. Add the `solid` object to the `solids` array of a network.
2. Give the network nodes the same names as the mesh terminals.
3. Solve the network with a 4 K bath and a 4 W heater.
4. Use the original mesh and the solution to calculate the field.

This example does all four steps and writes a VTK file for ParaView.

```sh
python - <<'PY'
import json
from pathlib import Path

import holdmydewar as hmd

mesh = json.loads(Path("examples/bar.json").read_text())
network = {
    "nodes": [
        {"name": "cold", "fixed_k": 4},
        {"name": "warm", "initial_k": 25, "power_w": 4},
    ],
    "solids": [hmd.reduce_mesh(mesh)["solid"]],
}
solution = hmd.solve(network)
field = hmd.field_from_solution(mesh, solution)
print(f'Warm end = {solution["nodes"]["warm"]["temperature_k"]:.2f} K')
print(f'Volume mean = {field["volume_mean_k"]:.2f} K')
print(f'Heat flow at cold port = {field["port_heat_w"]["cold"]:.2f} W')
print(f'Heat flux along x = {field["heat_flux_w_m2"][0][0]:.1f} W/m²')
Path("results").mkdir(exist_ok=True)
hmd.write_vtk("results/bar.vtk", mesh, field)
PY
```

The warm end is at 44 K. The volume mean is 24 K. The x component of heat flux is −4000 W/m².

A positive `port_heat_w` supplies heat to the solid. Thus, the cold port gives −4 W and the bath receives +4 W. The sum of the port powers and patch powers is `imbalance_w`.

| Result field | Interpretation |
|---|---|
| `temperature_k` | Temperature in K at each vertex, in input order |
| `heat_flux_w_m2` | Heat flux vector in W/m² for each tetrahedron, in input order |
| `volume_mean_k` | Volume mean of the interpolated vertex temperatures |
| `relative_residual` | Relative error in the heat balance equations at free vertices |

Keep the geometry, material, terminal order and names the same for `reduce_mesh` and `field_from_solution`. Compare the maximum and minimum vertex temperatures with the material limits. A heat source inside the part can cause a higher temperature than the terminal temperatures.

## Distributed heating

A port sets one temperature at all its vertices. A patch distributes a specified power over an area or a volume. The temperature can change across a patch.

### Apply power to an end face

The [field input](../examples/bar_field.json) specifies a cold port at 4 K and a heater patch at the opposite end.

```sh
holdmydewar field examples/bar_field.json
```

The heater supplies 0.4 W over 0.001 m². The heat flux toward the bath is 400 W/m². The mean temperature of the heater is 8 K. The mean temperature of the bar is 6 K.

### Combine internal heat and radiation

The [heated bar](../python/heated_part.py) has a clamp on the cold plate. The bar dissipates 10 mW throughout its volume. One end receives radiation through an aperture.

```sh
python python/heated_part.py
```

| Quantity | Expected value |
|---|---:|
| Radiation at the end face | 1.636 mW |
| Heat load on the plate from the bar | 11.636 mW |
| Clamp temperature | 2.768 K |
| Mean bar temperature | 3.117 K |
| Maximum vertex temperature | 3.314 K |

Use `--power-w 0` to isolate the effect of radiation. To measure the effect of mesh size, increase `--refinement` from 2 to 3. Keep the ray count constant for that comparison. Then change only `--rays` to measure the effect of ray sampling.

The example distributes the net radiation uniformly over the end face. If the location of the heat input is important, use [local radiation](coupled.md).

### Field inputs

The `field` command takes `mesh`, `port_k` and optional `patch_w`. Specify total power in watts for each patch. A negative power removes heat.

| Known quantities | `port_k` | `patch_w` |
|---|---|---|
| All terminal temperatures | Temperatures of ports and effective temperatures of patches | No entry |
| Port temperatures and patch powers | All port temperatures | All patch powers |
| Patch powers on a part without ports | Effective temperature of the first patch | Powers of all other patches |

For a part without ports, the heat balance determines the power of the first patch.

The field `patch_mean_k` gives the mean temperature. The network uses `patch_k`, the temperature that corresponds to the mean thermal potential U = ∫k(T) dT. The two values can differ when conductivity changes with temperature. Use `patch_mean_k` to report the mean surface temperature.

## Import a STEP component

Use [Gmsh](https://gmsh.info/doc/texinfo/gmsh.html#t20) to convert a STEP solid to a volume mesh. A physical group in Gmsh identifies a volume or a set of faces. The [importer](../python/holdmydewar/import_gmsh.py) uses the surface names to select the thermal boundary conditions.

1. Open the `.step` or `.stp` file in Gmsh.
2. Select one connected solid with one material.
3. Assign the solid to a physical volume group.
4. Give each terminal or contact area a separate physical surface name.
5. Generate a three-dimensional mesh with first-order tetrahedra.
6. Export the selected volume and named surfaces in MSH format.
7. For an assembly, repeat these steps for each part in the same coordinate system.

Each file must contain one physical volume group. Select at least two named surfaces for the importer. You can group faces that have the same boundary condition.

| Physical surface | Import option | Thermal model |
|---|---|---|
| Face at a uniform temperature | `--ports` | All mesh nodes on the face share one thermal network node. |
| Heated face | `--patches` | A specified power enters through the surface. |
| Joint or radiating surface | `--patches` | The [contact](contacts.md) or [radiation](coupled.md) model uses the surface triangles. |

For an assembly, specify the material of each part and the conductance of each joint. Two faces can touch in the STEP model and have a temperature difference under load.

## Convert a Gmsh mesh

The [reference mesh](../examples/bar.msh) uses millimeters. Its end faces have the names `cold` and `warm`. The thermal conductivity is 10 W/(m K).

1. Install the mesh importer in your Python environment.

   | Environment | Command |
   |---|---|
   | uv project | `uv add 'holdmydewar[mesh]'` |
   | Active virtual environment with uv | `uv pip install 'holdmydewar[mesh]'` |
   | Active virtual environment with pip | `python -m pip install 'holdmydewar[mesh]'` |

2. Set `--scale-m` to the number of meters per unit in the exported mesh.
3. Calculate the conduction shape factor.

```sh
python -m holdmydewar.import_gmsh examples/bar.msh --scale-m 0.001 \
    --ports cold warm --material '{"kind":"constant","k_w_mk":10}' \
    | holdmydewar reduce
```

The expected `volume_m3` is 0.0001 m³. The expected `solid.shape_m[0][0]` is 0.010 m. If the volume differs, check the units of the exported coordinates.

For a clamp and a heater, replace `--ports cold warm` with `--ports cold --patches warm`. Use `--name` to change the part name.

The importer writes the mesh to standard output. To keep the complete mesh for [field calculations](#recover-temperatures-and-heat-flux), save the output before you run `reduce`.

```sh
mkdir -p results
python -m holdmydewar.import_gmsh examples/bar.msh --scale-m 0.001 \
    --ports cold warm --material '{"kind":"constant","k_w_mk":10}' \
    > results/bar.json
holdmydewar reduce results/bar.json
```

### Prepare a JSON mesh

| Field | Required data |
|---|---|
| `name` | Unique part name |
| `material` | [Conductivity model](physics.md#material-inputs) |
| `vertices_m` | List of `[x, y, z]` coordinates in meters |
| `tetrahedra` | Four zero-based vertex indices per element |
| `ports` | A `node` and a list of `vertices` for each isothermal terminal |
| `patches` | A `node`, a `kind` and the surface or volume selection |

For `reduce`, specify at least two independent terminals. Each terminal needs a different name. Port vertices cannot belong to two ports. Apply a load directly to the port if it covers the complete heater.

For a `surface` patch, give each exterior triangle once in `triangles`. For a `volume` patch, list the tetrahedron indices in `elements`. To select the full volume, do not specify `elements`. Examine `surface_area_m2` and `heated_volume_m3` before you convert a heat density to power.

To get the outward faces of a [heater patch](../examples/bar_surface.json), run this command.

```sh
holdmydewar surfaces examples/bar_surface.json
```

The result contains two triangles at x = 0.1 m. Use `heater` from the result as the `geometry` of a [probe](rays.md).

## Method and checks

For steady conduction, the heat flux is −∇U. The shape matrix relates terminal powers to differences in thermal potential. A terminal power can depend on all terminal temperatures. The matrix entries have units of meters.

For a separate model with constant conductivity, `responses` accepts a thermal resistance matrix. Specify `name`, `reference`, `ports` and a symmetric positive definite matrix `k_per_w`. The matrix satisfies T − T_ref = R Q.

| Check | Acceptance condition or action |
|---|---|
| Volume | Compare `volume_m3` with the volume of the design. If the volumes differ, examine the length scale. |
| Connectivity | Join adjacent tetrahedra across complete faces. A common edge or vertex is insufficient. |
| Balance and reciprocity | `relative_balance_error` and `relative_reciprocity_error` must each be at most 1e-6. |
| Equation residual | The default `tolerance` is 1e-10. The default `max_iterations` is 5000 per terminal. |
| Mesh resolution | Decrease the element size near joints and thin walls. Compare the temperature or load at the same location. |

A small residual indicates a solution on the current mesh. Compare results from two or more meshes to find the effect of element size. See [Verification](validation.md) for the analytical comparisons.
