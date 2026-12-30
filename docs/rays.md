# Radiation exchange

A warm surface can transfer heat to a cold part through an opening. The heat load depends on the area that the cold part can see and on reflections from other surfaces.

Monte Carlo ray tracing estimates this heat load by sampling many paths between surfaces. Use `trace` for one receiver. Use `exchange` for heat transfer between surfaces with uniform temperatures. If the temperature varies across a surface, use [local surface temperatures](coupled.md).

These calculations use geometric rays and opaque gray surfaces. The surfaces can absorb radiation or reflect it in diffuse or specular directions. For a small aperture, make sure that diffraction and wavelength effects are negligible. [Geometrical optics assumptions](https://doc.comsol.com/6.4/doc/com.comsol.help.roptics/roptics_introduction.2.02.html)

## Calculate the load on a sensor

In the [aperture example](../examples/aperture.json), a square sensor at 12 K faces a room at 295 K. Each side of the sensor is 8 mm long. Two circular apertures limit the view of the room.

1. Get the position and size of each opening.

   ```sh
   holdmydewar windows examples/aperture.json
   ```

   | Surface | Diameter | Distance from sensor | Horizontal offset |
   |---|---:|---:|---:|
   | `screen` | 40 mm | 100 mm | 0 mm |
   | `stop` | 30 mm | 150 mm | 6 mm |

2. Calculate the incident and absorbed power.

   ```sh
   holdmydewar trace examples/aperture.json
   ```

3. Compare the results with the table. The example uses `seed = 718` and 250000 ray histories.

   | Result field | Expected value | Meaning |
   |---|---:|---|
   | `direct_w` | 277.69 µW | Incident power from direct paths |
   | `reflected_w` | 103.11 µW | Incident power from reflected paths |
   | `incident_w` | 380.80 µW | Total incident power |
   | `net_absorbed_w` | 247.47 µW | Heat load after absorption and emission |
   | `net_absorbed_se_w` | 0.436 µW | Estimated standard error of the heat load |

The sensor absorptance is 0.65. Use the net absorbed power for the thermal load. A positive value heats the sensor. A negative value cools it.

## Check the heat load between square plates

The [square plates](../examples/square_plates.json) have sides of 0.1 m and a separation of 0.1 m.
Two triangles form the warm plate at 300 K. The cold plate and the enclosure are at 4 K.
All surfaces are black.

1. Calculate the heat load on the cold plate.

   ```sh
   holdmydewar trace examples/square_plates.json
   ```

2. Compare `sources.warm.view_factor` with the [analytical view factor for parallel rectangles](https://fchartsoftware.com/ees/heat_transfer_library/shape_factors/hs201.htm).
3. Compare `net_absorbed_w` with the heat load in the table.

   | Quantity | Analytical value | Calculated value | Standard error |
   |---|---:|---:|---:|
   | View factor | 0.199825 | 0.199661 | 0.000390 |
   | Heat load on the cold plate | 0.91780 W | 0.91704 W | 0.00179 W |

The example uses 1048576 histories and `seed = 124907`. A positive heat load heats the cold plate.
If the difference exceeds five standard errors, check the plate dimensions and the direction of the receiver normal.

The wheel includes Embree for ray searches on triangle meshes. The same search applies to surfaces from STL files.
To compare the result with the Rust search, set `HOLDMYDEWAR_RAY_BACKEND` to `rust`.
Use the same model and seed for both calculations. Set the variable to `auto` to restore the default.

## Small openings

The [pinhole example](../examples/pinhole.json) has a black disk at 4 K. A screen at 4 K separates the disk from the room. The disk and the opening each have a radius of 1 mm. The distance between them is 0.5 m.

```sh
holdmydewar trace examples/pinhole.json
```

The expected heat load is **5.3964 nW**. The view factor to the room is approximately 0.000004. With 100000 rays from a cosine distribution, the probability that all rays miss the opening is approximately 67%.

**Importance sampling** directs more rays toward small openings. The calculation adjusts each weight to account for the change in sampling probability. A sampling region in `windows` specifies where to direct these rays. A solid wall still blocks a ray that enters the region.

### Examine the detected openings

The `windows` command accepts a `trace` or `exchange` scene. Each result identifies a sampling region by its `kind`, `area_m2` and position in model coordinates. For a surface, the result also gives the `node` and zero-based `surface_index`.

holdmydewar detects panel holes, open cylinder ends and closed inner edges on flat mesh patches. The list gives the fixed sampling regions. holdmydewar can also direct rays through overlapping openings and gaps or along paths with mirror reflections.

A sampling region can include part of a wall. The `view_factor` gives the fraction of diffuse radiation that reaches each surface directly.

### Rings and obstructed openings

Use `annulus` for a ring. The inner radius must be positive and smaller than the outer radius.

```json
{"kind": "annulus", "inner_radius_m": 0.0099, "outer_radius_m": 0.010}
```

For an annular panel, the ring is solid and the center is open. For an annular hole, the ring is open and the center retains the panel material.

If the central plug has a different temperature or finish, model the plug as a separate disk. holdmydewar can direct rays through the clearance around a circular plug or along the edges of a rectangular plate.

### Openings in meshes

The list can include both ends of a through hole. A blind recess can also appear in the list. If an opening is missing, make sure that adjacent triangles share complete edges.

For a curved cutout or a gap between parts, add a sampling region in model coordinates. Put `aperture_sampling` at the top level of the scene. This example targets a gap 2 mm wide and 0.2 mm high.

```json
{
  "aperture_sampling": {
    "windows": [
      {
        "center_m": [0, 0, 0.15],
        "normal": [0, 0, 1],
        "x_axis": [1, 0, 0],
        "shape": {"kind": "rectangle", "width_m": 0.002, "height_m": 0.0002}
      }
    ]
  }
}
```

| Field in `aperture_sampling` | Default | Function |
|---|---:|---|
| `automatic` | `true` | Detect openings automatically. Set to `false` to use only the specified sampling regions. |
| `windows` | `[]` | Additional disks, rings or rectangles for sampling from either side |
| `max_guided_legs` | 2 | Maximum number of successive directions with importance sampling. Set to zero for cosine sampling. |

### Check the sampling regions and ray counts

1. Compare `sampling_windows` with the list from `windows`.
2. Examine `guided_origins` and `guided_rays` for extra position and direction samples.
3. For each heat source, examine `first_hit_histories` and `positive_histories`.
4. If the heat load is zero, examine `unseen_net_upper_95_w`.
5. Compare the [three error measures](aperture-sampling.md) with the tolerance for the heat load.

A ray history includes all reflections and extra samples from one initial trial. A single history can reach several sources. With importance sampling, use the weighted `view_factor` to account for the different sampling probabilities.

## Define the scene

Specify lengths in meters and temperatures in kelvins. Use the same coordinate system for all objects.

| Object | Required fields | Function |
|---|---|---|
| `probe` | `node`, `temperature_k`, `absorptance` and a face or `geometry` | Receiver in a `trace` scene |
| `environment` | `node`, `temperature_k` | Black surroundings for rays that miss all surfaces |
| Each entry in `surfaces` | `node`, `temperature_k`, `emissivity`, `geometry` | Opaque surface with two faces |

A node can have several surfaces with different finishes at one temperature. For the probe, specify either `geometry` or a flat face with `center_m`, `normal` and `shape`. The normal points toward the observed hemisphere. Include the probe only once.

### Geometry and orientation

| `geometry.kind` | Input |
|---|---|
| `panel` | `center_m`, `normal`, optional `x_axis`, `boundary` and `holes`. A panel without a boundary is infinite. |
| `cylinder` | `center_m` at midlength, `axis`, `radius_m`, `length_m`. Add the end caps separately. |
| `sphere` | `center_m` and `radius_m` |
| `triangles` | `vertices_m` with three `[x, y, z]` points per triangle |
| `stl` | `path`, `scale_m` and optional `translation_m`. holdmydewar multiplies coordinates by the scale before translation. |

A shape can be a `disk` with `radius_m`, a `rectangle` with `width_m` and `height_m`, or an [annulus](#rings-and-obstructed-openings). Each hole has a `shape` and an optional `offset_m` in local x and y. For a rotated rectangle or an offset hole, specify `x_axis`. The local y direction is normal × x.

For an emitting panel, keep holes inside the boundary and separate from each other. The holes can cover a maximum of 99% of the panel area. For a thin rim, use an annulus or a triangle mesh.

The front face follows the panel normal, the outward direction of a cylinder or sphere, or the vertex order of a triangle. Use `"reverse": true` on a probe to observe the other side. For an STL file, examine the vertex order and the [file path](commands.md#input-and-output). Use `scale_m = 0.001` for millimeters.

For an opening with a finite thickness, include its side walls. To get the outward triangles from a thermal mesh, use [`surfaces`](mesh.md#prepare-a-json-mesh).

### Surface finish

The optional `specular` value specifies the fraction of reflected power that follows the mirror direction. The range is 0 to 1. The default is 0 for diffuse reflection. A surface with zero emissivity reflects all incident power.

By default, the two faces have the same finish. For a different back coating, specify `"back": {"emissivity": 0.8, "specular": 0.1}`. Without `specular` in `back`, the back face has diffuse reflection.

For a thin screen in vacuum, include emission from each side. For a closed solid with outward normals, set `"back": {"emissivity": 0}` to prevent emission into the solid.

## A whole shield as the receiver

The [spherical receiver](../examples/spheres.json) has a radius of 0.10 m and a temperature of 4 K. Its enclosure has a radius of 0.20 m and a temperature of 80 K.

```sh
holdmydewar trace examples/spheres.json
```

The analytical heat load is 106.132 mW. The calculation gives 106.140 mW. For the inner face, use the enclosure as the probe. Set `reverse` to `true`.

## Transport and precision

A source with temperature Tᵢ contributes a mean weight wᵢ. For probe area A, absorptance α and temperature Tₚ, the heat rates are

```text
incident_w     = A σ Σ wᵢ Tᵢ⁴
net_absorbed_w = α A σ Σ wᵢ (Tᵢ⁴ − Tₚ⁴)
```

Each entry in `sources` gives the geometric `view_factor`, the first absorption `direct_weight` and the total `weight` after reflections. A positive `net_to_probe_w` supplies heat to the probe. The effective exchange area is α A wᵢ.

| Setting | Default | Function |
|---|---:|---|
| `rays` | 100000 | Number of independent histories. The minimum is 2. |
| `seed` | 0 | Random seed for reproducible results |
| `max_bounces` | 256 | Maximum number of interactions on a path |
| `min_weight` | 1e-8 | Stop when the product of reflectances decreases to this limit. Zero disables this cutoff. |
| `epsilon_m` | 1e-10 m | Minimum distance to the next intersection. Keep it smaller than the smallest gap. |

Use `net_to_probe_se_w` for a source and `net_absorbed_se_w` for the total. Contributions from different sources can be correlated. See [Aperture accuracy](aperture-sampling.md) for the error checks.

## Reuse a trace in a thermal network

The returned `links` connect the sources to the probe. Add each link once. If only the temperatures change, use the same links. If geometry or surface properties change, run `trace` again.

```sh
python - <<'PY'
import json
from pathlib import Path

import holdmydewar as hmd

path = Path("examples/aperture.json")
scene = json.loads(path.read_text())
trace = hmd.trace(scene, base_dir=path.parent)
objects = [scene["probe"], scene["environment"], *scene["surfaces"]]
temperatures = {obj["node"]: obj["temperature_k"] for obj in objects}
nodes = [{"name": name, "fixed_k": t} for name, t in temperatures.items()]
result = hmd.solve({"nodes": nodes, "links": trace["links"]})
print(f'Sensor load = {result["nodes"]["sensor"]["load_w"] * 1e6:.2f} µW')
PY
```

The network gives the same sensor load of 247.47 µW. To include exchange between the other surfaces, use `exchange`.

## Radiation between all surfaces

The [shells example](../examples/shells.json) has an inner mass, a screen and a room. The screen blocks all paths from the room to the mass.

```sh
holdmydewar exchange examples/shells.json
```

The mass receives 106.21 mW from the screen. The room supplies 107.35 W. The result `net_absorbed_w` gives the signed heat load for each node.

1. Remove `probe` from the scene.
2. Give each surface a finite area.
3. Include each physical sheet once.
4. Give the environment a separate node.
5. Compare `forward_m2` and `reverse_m2` for each pair with two estimates.
6. If the difference is more than several combined standard errors, examine the geometry.
7. If the geometry is correct, increase `rays`.

Each emitting side uses the specified number of histories. For a pair of finite surfaces, holdmydewar combines the two estimates into one `exchange_area_m2`. The field `se_m2` gives its standard error. A positive `heat_w` shows heat flow from `from` to `to`.

A pair with zero estimated area has no link. Examine `unseen_area_upper_95_m2` for this pair. The field `unseen_heat_upper_95_w` gives the power limit at the specified temperatures. If the temperatures change, calculate the limit again.

### Calculate the screen temperature

This example connects the screen to a 50 K sink through a mount with a conductance of 5 W/K.

```sh
python - <<'PY'
import json
from pathlib import Path

import holdmydewar as hmd

scene = json.loads(Path("examples/shells.json").read_text())
optics = hmd.exchange(scene)
mount = {
    "name": "mount", "from": "screen", "to": "sink",
    "law": {"kind": "conductance", "w_per_k": 5},
}
model = {
    "nodes": [
        {"name": "ambient", "fixed_k": 295},
        {"name": "mass", "fixed_k": 4},
        {"name": "screen", "initial_k": 80},
        {"name": "sink", "fixed_k": 50},
    ],
    "links": [*optics["links"], mount],
}
nodes = hmd.solve(model)["nodes"]
print(f'Screen temperature = {nodes["screen"]["temperature_k"]:.3f} K')
print(f'Load on mass = {nodes["mass"]["load_w"] * 1e3:.3f} mW')
PY
```

The screen temperature is 71.498 K. The heat load on the mass decreases to 67.758 mW.
