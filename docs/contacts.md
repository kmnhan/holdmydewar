# Thermal contacts

Thermal contact resistance causes a temperature difference between two surfaces when heat flows across a joint. For a joint with a thermal resistance of 5 K/W, a heat flow of 0.4 W gives a temperature difference of 2 K.

If each surface has a uniform temperature, use a [network link](physics.md#conduction-and-interfaces). If the temperature varies along either surface, use `contacts`. This calculation gives the temperature on each side of the joint and the local heat flux. Check [mesh convergence](#mesh-convergence) before you use the results.

## Start with a 4 K bath

The [bar](../examples/contacts.json) has a 0.4 W heater at one end. A joint connects the other end to a 4 K bath. The contact area is 0.001 m². The contact conductance per unit area is 200 W/(m² K).

```sh
holdmydewar contacts examples/contacts.json
```

| Result field | Expected value |
|---|---:|
| `converged` | `true` |
| `solution.nodes.bath.load_w` | 0.400 W |
| `contacts.joint.to_mean_k` | 4.000 K |
| `contacts.joint.from_mean_k` | 6.000 K |
| `solution.nodes.heater.temperature_k` | 10.000 K |

The joint resistance is 1/(h A) = 5 K/W. The bar resistance is 10 K/W. A power of 0.4 W causes a temperature drop of 2 K across the joint and 4 K along the bar.

### Connect two solids

The [two-bar example](../examples/contact_pair.json) puts a second bar between the joint and the bath.

```sh
holdmydewar contacts examples/contact_pair.json
```

The second bar increases the heater temperature from 10 K to 14 K. The joint faces are at 10 K and 8 K. The temperature difference across the joint stays at 2 K.

## Define a joint

A study contains a `network`, a list of `meshes`, a list of `contacts` and optional `options`. Use the same coordinate system for all parts.

1. Define the contact area as a named `surface` patch on the first mesh.
2. Set `from.mesh` and `from.patch` to the names of the part and patch.
3. Select the opposite side of the joint from the table below.
4. Specify `h_w_m2k` in W/(m² K).
5. Connect the remaining ports and load patches to nodes in the network.
6. Remove any network link or reduced solid that duplicates this heat path.

| Opposite side | Fields in `to` | Example |
|---|---|---|
| Isothermal bath or stage | `node` | `{"node": "bath"}` |
| Second solid | `mesh` and `patch` | `{"mesh": "cold_bar", "patch": "top"}` |

Each connected assembly needs at least two different external terminals. A joint patch specifies the contact area. It does not need a separate network node. For a distributed load, the network terminal uses the mean temperature of the patch.

### Specify the contact area

The two patches must have the same position and area. Their outward normals must point in opposite directions. Planar faces can have different triangulations. On a curved surface, match the facets of the two meshes.

For each triangle, the relative overlap error must be 1e-8 or less. For a larger error, compare the coordinates and boundaries of the two patches. Use a separate patch for each region with a different conductance. Each triangle can belong to only one joint.

### Specify the conductance

For a uniform joint with known total conductance G and area A, use h = G/A. At constant h, an increase in area increases the total conductance. Use a measured value for the applicable clamp force and surface finish.

For constant h, the local heat flux is h(T₁ − T₂). For a temperature-dependent joint, add a `temperature` object to the contact. This example gives h = 200 W/(m² K) at 5 K.

```json
{
  "name": "joint",
  "from": {"mesh": "warm_bar", "patch": "base"},
  "to": {"mesh": "cold_bar", "patch": "top"},
  "h_w_m2k": 200,
  "temperature": {"t_ref_k": 5, "exponent": 1, "min_k": 1, "max_k": 50}
}
```

holdmydewar integrates h(T) between the two local temperatures. The two temperatures must stay in the specified range. The [power law](physics.md#temperature-dependent-contacts) also applies to a complete joint.

## Read the result

| Field | Interpretation |
|---|---|
| `solution` | Heat balance and temperatures of the network |
| `contacts.joint.heat_w` | Net heat flow, positive from `from` to `to` |
| `forward_w`, `reverse_w` in the joint | Heat flow magnitudes in the two directions. Their difference is `heat_w`. |
| `minimum_flux_w_m2`, `maximum_flux_w_m2` | Lowest and highest local heat flux at the joint |
| `parts` | Mean, minimum and maximum temperatures for each part and the locations of the two extrema |
| `levels` | One result for each mesh, in order of refinement |
| `fields` | Meshes, vertex temperatures and heat flux vectors from the last level if `include_fields` is `true` |

A small net flow can occur when large heat flows cross different parts of a joint in opposite directions. Compare `forward_w` with `reverse_w`. For a temperature-dependent conductance, refine the mesh near a change in flux direction to find the local minimum and maximum.

## Mesh convergence

The [strip example](../python/contact_strip.py) has a heater at one end and a cold contact along its underside.

```sh
python python/contact_strip.py
```

The bath receives 10 mW on every mesh. The heater temperature changes from 4.15803 K to 4.15867 K. At the last level, the maximum temperature change is 0.417 mK. The total power alone cannot show this change.

1. Make sure that `converged` is `true`.
2. In the last level, compare `change.temperature_k` with the temperature tolerance.
3. Use `change.temperature_at` to find the largest change.
4. Make sure that `change.heat_ratio` is at most 1.
5. Use `change.limiting_heat` to identify the power closest to its limit.

For each power, the limit is the absolute tolerance plus the relative tolerance times the larger of the two magnitudes. The check includes changes in the local heat flux across each joint. The field `change.redistributed_w` gives the largest integral of the absolute flux change.

The last comparison uses uniform refinement of the complete mesh. If a change is outside its tolerance, holdmydewar sets `consecutive_passes` to zero. The result measures sensitivity to mesh size. For a curved surface, compare two initial meshes with different facet sizes.

### Refinement settings

Set these fields in `options`. Select tolerances smaller than the temperature and power margins for the design.

| Field | Default | Function |
|---|---:|---|
| `temperature_tolerance_k` | 0.001 K | Maximum change at a node or vertex and limit on `bound_violation_k` |
| `heat_tolerance_w` | 1e-6 W | Absolute power tolerance |
| `relative_heat_tolerance` | 0.001 | Relative power tolerance |
| `required_passes` | 2 | Consecutive successful comparisons |
| `max_levels` | 5 | Maximum number of meshes, including the initial mesh |
| `max_tetrahedra` | 500000 | Total element limit across all parts per level |
| `refinement` | `"contact"` | Refine near joints first. Use `"uniform"` to refine all elements at each level. |
| `max_material_iterations` | 60 | Iteration limit for temperature-dependent properties at each level |
| `include_fields` | `false` | Include the last meshes and field data |

### If the mesh does not converge

For `converged = false`, the report contains the last complete level. The command returns [exit code 2](commands.md#exit-codes). In Python, `ContactConvergenceError.report` contains the result. Use `hmd.contacts(study, require_converged=False)` to get this report directly.

| `stop_reason` | Action |
|---|---|
| `max_levels` | Find the location of the largest change. Refine the initial mesh there or increase `max_levels`. |
| `max_tetrahedra` | Examine the initial element count. If memory permits, increase `max_tetrahedra`. |

To see the temperature field in ParaView, export the 50 mm strip.

```sh
mkdir -p results
python python/contact_strip.py --length-mm 50 --vtk results/strip.vtk
```

The heater temperature is 4.17212 K. For a VTK export, use the mesh in `fields`. It contains the vertices that refinement added.

To estimate the effect of a range of joint conductances, [sample the contact coefficient](uncertainty.md#sample-a-contact-coefficient).

[Contact verification](contact-validation.md) gives analytical solutions and published benchmark results.
