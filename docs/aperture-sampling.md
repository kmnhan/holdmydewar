# Aperture accuracy

Use this procedure for a small opening, a partial obstruction or a zero heat load. The [radiation guide](rays.md) describes the geometry and surface properties.

## Compare the pinhole load with the analytical solution

A disk and an opening have the same radius r. Their centers are on the same axis. The distance between the parallel planes is h. The exact view factor F is

```text
b = 2 + (h/r)²
F = 2 / [b + √(b² − 4)]
```

In the [pinhole model](../examples/pinhole.json), r = 0.001 m and h = 0.5 m. The view factor is 3.999968 × 10⁻⁶. The room is at 295 K. The disk and the screen are at 4 K. The analytical net load on the disk is 5.39642537 nW.

1. Run the model with and without importance sampling.

   ```sh
   python - <<'PY'
   import json
   from pathlib import Path

   import holdmydewar as hmd

   scene = json.loads(Path("examples/pinhole.json").read_text())
   for limit in (2, 0):
       scene["aperture_sampling"] = {"max_guided_legs": limit}
       result = hmd.trace(scene)
       room = result["sources"]["room"]
       load = result["net_absorbed_w"] * 1e9
       upper = result["unseen_net_upper_95_w"] * 1e9
       print(limit, room["first_hit_histories"], f"{load:.5f} nW", f"{upper:.2f} nW")
   PY
   ```

2. Compare the results for 100000 histories and seed 0.

   | `max_guided_legs` | Direct hits on the room | Net load | Upper limit for unseen sources |
   |---:|---:|---:|---:|
   | 2 | 100000 | 5.39643 nW | 0.00 nW |
   | 0 | 0 | 0.00000 nW | 40.42 nW |

Importance sampling gives the small opening more samples. Each sample carries a weight that accounts for its probability. The calculation also includes rays outside the sampling region. Thus, 100000 direct hits can correspond to a view factor of only 0.000004.

With cosine sampling, this sample has no direct hits on the room. The zero estimate has a zero sample standard error. The upper limit of 40.42 nW includes the analytical load.

## Estimate three sources of error

| Question | Field in `trace` | Action if the value is too large |
|---|---|---|
| How much does ray sampling change the estimate? | `net_absorbed_se_w` | Increase `rays`. Use different seeds for the next runs. |
| How much heat can come from sources with no observed contribution? | `unseen_net_upper_95_w` | Examine the openings. Add [sampling regions](rays.md#openings-in-meshes) where necessary. |
| What is the power limit for incomplete paths? | `unresolved_net_bound_w` | Increase `max_bounces` or decrease `min_weight`. |

Compare each value with the tolerance for the heat load. Each field measures a different effect. Their sum is not a joint confidence limit.

For `exchange`, examine `se_m2` for each pair. The fields `unseen_heat_upper_95_w` and `unresolved_bound_w` give the power limits for the scene.

### Sampling error

A ray history contains the direct path, the reflected paths and all additional samples from the same trial. The standard error uses independent histories. If the histories have similar variance, four times as many histories decrease the standard error by approximately half.

Use `view_factor_se` for direct visibility and `net_to_probe_se_w` for the load from one source. For the total load, use `net_absorbed_se_w`. This value includes the correlation between sources.

### Unobserved contributions

If N independent histories give zero contributions, the one-sided 95% limit on mean weight is 1 − 0.05^(1/N). The limit applies to the sampled part of the path. The limit for the complete scene accounts for the number of sources.

| Observation | Result field |
|---|---|
| No direct hit on a source | `unseen_view_factor_upper_95` |
| No absorbed weight from a source | `unseen_weight_upper_95` and `unseen_net_upper_95_w` |
| Neither direction gives an exchange area | `unseen_area_upper_95_m2` and `unseen_heat_upper_95_w` |

A source that has some hits can have a second path that no ray detects. Examine the narrow gaps. Then examine the reflected paths. A blocked opening can give a positive statistical limit. The limit adds no heat to the network.

### Paths that stop at a limit

The sum of all source weights and `unresolved_weight` must be close to one. The unresolved weight is the energy fraction on paths that stop at the reflection limit or cutoff.

For incident power, examine `unresolved_incident_bound_w`. For net power, examine `unresolved_net_bound_w`. More histories decrease the sampling error. To decrease the unresolved weight, change the reflection limit or cutoff.

## Examine an opening in a new model

1. Compare the coordinates and dimensions of each sampling region with the opening.
2. Make sure that the model includes all walls, stops and plugs.
3. If a path has a mirror reflection, examine the aperture image in the mirror plane.
4. For a narrow gap, compare the result with a second run at a higher ray count.
5. Do the calculation again with a different `seed`.
6. If a small change in alignment affects the load, do the calculation again at the alignment limits.

On a cylinder or sphere, launch positions are uniform over the area. If only a small region can see the aperture, increase the number of histories. For a flat panel or triangle mesh, importance sampling can also concentrate the initial positions near the opening.

See [Aperture verification](validation.md#aperture-sampling) for checks with multiple stops, reflections and thin clearances.
