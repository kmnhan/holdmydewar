# Radiation and surface temperature

Use `coupled` when the position of a heat source affects the temperature of a part. holdmydewar calculates radiation, conduction, heat flow across joints and cryocooler loads together. Each point on a surface emits radiation at its local temperature.

## Calculate a peak temperature

The [bar example](../examples/coupled.json) has an exposed end and a joint to the cold stage. A two-stage cryocooler removes the heat. Only the room has a fixed temperature.

```sh
holdmydewar coupled examples/coupled.json
```

| Result field | Expected value |
|---|---:|
| `converged` | `true` |
| `solution.nodes.first.temperature_k` | 36.400 K |
| `solution.nodes.bath.temperature_k` | 3.100 K |
| `parts.bar.minimum_k` | 5.100 K |
| `parts.bar.maximum_k` | 9.100 K |
| `radiation.part_balances.bar.radiation_w` | +0.400 W |
| `radiation.part_balances.bar.contact_w` | −0.400 W |

The temperature decreases by 4 K along the bar and by 2 K across the joint. The cold stage must remove 0.4 W. For a different cryocooler, replace the [stage temperatures and heat loads](physics.md#stage-temperatures-from-applied-loads).

## Move an aperture

A [cold strip](../python/radiation_strip.py) has a mount at one end. A square aperture admits radiation from a 300 K room. The distance from the mount to the center of the aperture changes between runs.

```sh
python python/radiation_strip.py --center-mm 10
python python/radiation_strip.py --center-mm 90
```

| Aperture position | Net heat input | Center of heat input | Mean tip temperature |
|---:|---:|---:|---:|
| 10 mm | 9.57836 mW | 10.741 mm | 4.09933 K |
| 90 mm | 9.57836 mW | 89.259 mm | 4.47537 K |

The tip is **0.376 K warmer** in the second case. The heat travels farther through the strip to the mount. The total heat load changes by less than 0.00001 mW.

To see the temperature and flux distributions in ParaView, export the two fields.

```sh
mkdir -p results
python python/radiation_strip.py --center-mm 90 \
    --vtk results/volume.vtk --surface-vtk results/surface.vtk
```

The volume file contains vertex temperatures and conductive heat flux vectors. The surface file contains temperatures and signed radiation fluxes.

## Model a part

Start with a [contact study](contacts.md) or the [bar example](../examples/coupled.json). A study needs `network`, `meshes` and `radiation`. Add `contacts` for joints and `options` for mesh refinement.

1. Give each part a [tetrahedral mesh](mesh.md), a material and a heat path to a temperature reference.
2. Put each set of exposed triangles in a `surface` patch.
3. For each change in surface finish, start a separate patch.
4. In `radiation.surfaces`, set `mesh` to the part name.
5. Set `patch` to the `node` name of the mesh patch.
6. Specify `emissivity` and, if necessary, `specular`.
7. Add all optical obstructions and the surroundings.
8. Remove any network links, enclosures or reduced solids that duplicate these heat paths.

A surface patch can contain many triangles with different temperatures. A face can belong to only one radiation patch. Keep the contact faces separate. For a sheet with two exposed sides, define a patch on each side.

### Boundary choices

| Field in `radiation` | Use | Temperature |
|---|---|---|
| `surfaces` | Exposed mesh patches | Local temperature at each point |
| `environment` | Black surroundings for rays that leave the scene | Network node with `fixed_k` |
| `reservoirs` | Black obstructions with two faces, each with a `node` and `geometry` | Network node with `fixed_k` |
| `bodies` | Isothermal objects with `node`, `geometry`, `emissivity` and optional `specular` | Fixed or calculated node temperature |

Without `environment`, the scene must prevent all rays from escaping. An emitting body must have a finite area. The two sides of a body have the same finish. The reported heat flows exclude exchange between prescribed black surroundings.

Use the [scene geometry conventions](rays.md#geometry-and-orientation) for bodies and reservoirs. Emissivity equals absorptance. The `specular` fraction applies to reflected power. Each coefficient must be between 0 and 1. Keep the geometry and optical properties constant during the calculation.

### Surface coverage

Only the specified surfaces, reservoirs and bodies obstruct rays. The `radiation.omitted_faces` count includes all exterior mesh triangles outside the radiation patches. In the bar example, only the end receives radiation. The other 10 faces have no radiation load.

If the count is unexpected, compare the patch definitions with the exterior surfaces. If a ray strikes the back of a mesh face, examine the model for an open edge or missing wall.

## Read the result

The [network and contact results](contacts.md#read-the-result) include the radiation load. Do not add the surface power to the node load a second time.

| Field in `radiation` | Interpretation |
|---|---|
| `surfaces` | Results for each `mesh.patch`, such as `bar.exposed` |
| `terminal_heat_w` | Positive power enters the specified network terminal. |
| `part_balances` | Radiation, contact, distributed and clamp powers for each part. Positive power enters the part. |
| `imbalance_w` | Sum of all surface and terminal powers from radiation |
| `pairs` | Effective exchange areas, directional estimates and uncertainties |
| `sampling` | Ray counts, uncertainty estimates and limits on missed heat |

### Surface results

| Field | Interpretation |
|---|---|
| `net_w` | Heat flow into the solid. A negative value shows local or net heat loss. |
| `heating_w`, `cooling_w` | Positive magnitudes of heat gain and heat loss |
| `heating_centroid_m`, `cooling_centroid_m` | Power-weighted positions in model coordinates. Zero power gives `null`. |
| `absorbed_w`, `emitted_w` | Gross absorbed and emitted powers |
| `integrated_emission_w` | Independent integral of εσT⁴ over the surface |
| `mean_k`, `standard_deviation_k` | Area mean and spatial variation of surface temperature |
| `flux_w_m2` | Mean radiation flux per triangle on the last mesh, with `options.include_fields` set to `true` |

The surface temperature variation describes a physical gradient. The standard errors in `radiation.sampling` describe uncertainty from ray sampling. If a local flux affects the design, calculate it again with more rays.

For variation in emissivity, dimensions or applied power, use [uncertainty analysis](uncertainty.md).

## Choose the numerical method

Set `radiation.sampling.method` to one of these values.

| Method | Application |
|---|---|
| `auto` | Default. holdmydewar selects quadrature when the geometry permits it. Otherwise it uses rays. |
| `quadrature` | One planar receiver facing black surroundings or a parallel infinite black screen with at most one rectangular opening |
| `rays` | Reflections, multiple openings, curved surfaces or an independent check of a quadrature result |

To compare the two methods at the same aperture position, run this command.

```sh
python python/radiation_strip.py --center-mm 90 --method rays
```

The mean tip temperature is 4.47532 K with rays and 4.47537 K with quadrature. The difference is approximately 0.05 mK.

### Sampling settings

Set these fields in `radiation.sampling`. For small apertures, specify the [sampling regions](rays.md#openings-in-meshes) in `radiation.sampling.aperture_sampling`.

| Field | Default | Function |
|---|---:|---|
| `rays` | 100000 | Initial number of histories per emitting side |
| `max_rays` | 4 × `rays` | Maximum number per side in one estimate |
| `batches` | 8 | Number of independent batches, from 2 to 64, with at least two histories per batch |
| `seed` | 0 | Initial random seed |
| `temperature_se_k` | Half the temperature tolerance | Limit on the standard error and absolute bias estimate at nodes and vertices |
| `heat_se_w` | Half the power tolerance | Limit on the standard error and absolute bias estimate for each node, cryocooler stage, joint and surface |
| `min_positive_histories` | 8 | Minimum effective sample count for significant heat paths |
| `temperature_ceiling_k` | Maximum calculated temperature | Upper temperature for estimates of missed heat. Include the hot surroundings. |
| `max_bounces` | 256 | Maximum interactions per path |
| `min_weight` | 1e-8 | Reflectance cutoff |
| `epsilon_m` | 1e-10 m | Minimum distance to the next intersection |
| `max_deposits` | 4000000 | Storage limit for radiation contributions per sample set or quadrature level |
| `compact_reflections` | `true` | Use less memory for multiple reflections. Set to `false` to keep each hit. |
| `profile` | `false` | Include calculation times in `radiation.profile` |

## Convergence criteria

1. Examine `converged` and `stop_reason`.
2. Compare `imbalance_w` for each part in `radiation.part_balances` with the specified power tolerance.
3. Examine `solution.imbalance_w` and `radiation.imbalance_w` separately.
4. In the last level, compare the temperature and power changes with the [mesh tolerances](contacts.md#refinement-settings).
5. For a ray calculation, examine `radiation.sampling` for the limits in the table below.

| Check | Fields in `radiation.sampling` |
|---|---|
| Temperature changes from ray sampling | `max_temperature_se_k`, `max_temperature_bias_k`, `limiting_temperature` |
| Power changes from ray sampling | `max_heat_se_w`, `max_heat_bias_w`, `limiting_heat` |
| Heat on faces with too few samples | `undersampled_heat_w` |
| Heat from [unobserved paths](aperture-sampling.md#unobserved-contributions) | `unseen_upper_95_w` for pairs and `unseen_region_upper_95_w` for surface regions |
| Heat on paths that reach the cutoff | `unresolved_bound_w` |

The standard error estimates random variation. The bias estimate measures the systematic shift due to a finite sample. Each value must be in tolerance. A `null` entry means that the result does not apply or is unavailable.

If a sampling error is above its limit, holdmydewar can increase the ray count to `max_rays`. The field `production_seed` identifies the last sample. For an independent check, use a different seed with a larger sample.

### If the calculation does not converge

The command returns [exit code 2](commands.md#exit-codes) with the last complete report. In Python, `CoupledConvergenceError.report` contains the result. Use `require_converged=False` to get this report directly.

| `stop_reason` | Action |
|---|---|
| `max_levels` or `max_tetrahedra` | Find the location of the largest temperature change. Refine the initial mesh there or increase the applicable limit. |
| `max_rays` or `insufficient_coverage` | Examine the error estimates and `validation_failure`. Increase `max_rays` or add sampling regions. |
| `unresolved_radiation` | Identify the pairs or regions without samples. Examine the openings and obstructions. |
| `truncation` | Increase `max_bounces` or decrease `min_weight`. |
| `max_deposits` | Set `compact_reflections` to `true`. If memory permits, increase `max_deposits`. |

## Compare cases with the same geometry and surface properties

The [two material cases](../examples/coupled_batch.json) have the same geometry and finish. The second case doubles the thermal conductivity from 10 to 20 W/(m K).

```sh
holdmydewar coupled-batch examples/coupled_batch.json
```

The maximum bar temperature decreases from 9.100 K to 7.100 K. Make sure that `converged` is `true` in each report.

Each case starts with the original `study`. An empty case `{}` repeats the original inputs. A `network` entry replaces the complete network. A `materials` entry changes the material for each specified mesh name.

### Compare mount temperatures with the same rays

The [strip model](../python/radiation_strip.py) has a bath at 4 K. The second case increases the bath temperature to 4.5 K. The third case uses the original bath and a higher strip conductivity.

```sh
cd python
python - <<'PY'
from copy import deepcopy

import holdmydewar as hmd
from radiation_strip import study, tip

case = study(0.09, method="rays")
case["radiation"]["sampling"].update(rays=400_000, max_rays=800_000)
network = deepcopy(case["network"])
bath = next(node for node in network["nodes"] if node["name"] == "bath")
bath["fixed_k"] = 4.5
cases = [
    {},
    {"network": network},
    {"materials": {"strip": {"kind": "constant", "k_w_mk": 150}}},
]
for report in hmd.coupled_batch(case, cases):
    temperature = tip(report["fields"]["strip"])
    reused = report["radiation"]["sampling"]["reused_histories"]
    print(f"Mean tip temperature = {temperature:.5f} K, reused histories = {reused}")
PY
cd ..
```

The mean tip temperatures are 4.47535 K, 4.97535 K and 4.33286 K. The last two reports show a positive count in `reused_histories`.

If the geometry, aperture position, surface finish or sampling settings change, start a new study. See [Local radiation verification](coupled-validation.md) for the independent temperature and flux comparisons.
