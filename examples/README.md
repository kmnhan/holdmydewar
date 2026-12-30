# Example library

[Install holdmydewar](../README.md#install-holdmydewar) in your Python environment. The [source archive](https://pypi.org/project/holdmydewar/#files) and the repository contain these files.

Run the commands from the directory that contains `examples/`. If you use uv in a separate project, activate its environment first.

The tables give the expected results. A period separates field names. Array indices start at zero. For example, `[1]` selects the second result.

## Heat flow and temperature

| Command | Result field | Expected value |
|---|---|---:|
| `holdmydewar solve examples/conduction.json` | `links.bar.heat_w` | 4.000 W |
| `holdmydewar material examples/material.json` | `[1].integral_w_m` | 712.001 W/m |
| `holdmydewar solve examples/ekin.json` | `nodes.bath.load_w` | 0.121052 W |
| `holdmydewar solve examples/enclosure.json` | `nodes.shield.temperature_k` | 55.818 K |
| `holdmydewar solve examples/cryostat.json` | `nodes.stage.temperature_k` | 4.760 K |
| `holdmydewar transient examples/cooldown.json` | `[29].nodes.block.temperature_k` | 4.125 K |

The [bar](conduction.json) has a constant thermal conductivity. The [copper example](material.json) gives the integral of conductivity from 4 K to 5 K. The [probe](ekin.json) uses conductivity integrals to calculate the heat load on a bath.

The [enclosure](enclosure.json) has two radiation cavities. The [cryostat](cryostat.json) also has supports, a blanket and a cooler. In the [cooldown example](cooldown.json), the last result gives the temperature after 60 s. To calculate the time to 10 K, [compare time steps](../docs/physics.md#select-a-time-step-for-a-target-temperature).

## Cryocooler performance

| Command | Result field | Expected value |
|---|---|---:|
| `holdmydewar solve examples/refrigerator.json` | `nodes.second.temperature_k` | 5.000 K |
| `holdmydewar solve examples/base_temperatures.json` | `nodes.sensor.temperature_k` | 2.890 K |
| `holdmydewar solve examples/copper_strap.json` | `nodes.payload.temperature_k` | 2.900 K |

Use [`cooler_maps`](refrigerator.json) for cooling power in watts at specified temperatures. Use [`load_maps`](base_temperatures.json) for stage temperatures in kelvins at specified heat loads. The [copper strap](copper_strap.json) includes the thermal resistance of a joint below 4 K.

To use the [same map in CSV format](cooler_map.csv), enter this command.

```sh
python python/base_temperatures.py --csv examples/cooler_map.csv
```

## Parameter studies

| Command | Result field | Expected value |
|---|---|---:|
| `holdmydewar batch examples/batch.json` | `[1].nodes.heater.temperature_k` | 8.000 K |
| `holdmydewar sweep examples/sweep.json` | `cases[0].solution.nodes.heater.temperature_k` | 5.000 K |
| `holdmydewar uncertainty examples/uncertainty.json` | `outputs.heater_k.mean` | 6.000 K |

The [batch](batch.json) contains two complete networks. The [sweep](sweep.json) changes the heater power in one network. When the heater power increases by 0.1 W, the temperature increases by 1 K.

To find the sensor temperature range, change the [four inputs](operating_range.json) in the two-stage example.

```sh
python python/base_temperatures.py --sweep examples/operating_range.json
```

All 81 cases converge. Case 62 gives the lowest sensor temperature (2.514 K). Case 18 gives the highest (4.781 K). Use `--rows` to get the inputs for each case.

The [uncertainty example](uncertainty.json) specifies a uniform distribution of heater power. The heater temperature is at or below 6.5 K in 75% of the samples.

To [check a sensor temperature limit](../docs/uncertainty.md#check-a-sensor-temperature-limit), use four input distributions.

```sh
python python/temperature_limits.py
```

The mean sensor temperature is 3.1067 K. The sensor temperature is at or below 3.2 K in 69.82% of the samples.

## Conduction and contacts

| Command | Result field | Expected value |
|---|---|---:|
| `holdmydewar reduce examples/bar.json` | `solid.shape_m[0][0]` | 0.0100 m |
| `holdmydewar surfaces examples/bar_surface.json` | `heater.vertices_m[0][0][0]` | 0.100 m |
| `holdmydewar field examples/bar_field.json` | `patch_mean_k.heater` | 8.000 K |
| `holdmydewar contacts examples/contacts.json` | `solution.nodes.heater.temperature_k` | 10.000 K |
| `holdmydewar contacts examples/contact_pair.json` | `solution.nodes.heater.temperature_k` | 14.000 K |

The [bar mesh](bar.json) and the [Gmsh file](bar.msh) specify the same part. The [heater face](bar_surface.json) is at x = 0.1 m. A heat input of 0.4 W gives a [temperature difference](bar_field.json) of 4 K along the bar. The [joint](contacts.json) increases the heater temperature by 2 K. A [second bar](contact_pair.json) increases it by 4 K more.

## Radiation

| Command | Result field | Expected value |
|---|---|---:|
| `holdmydewar windows examples/aperture.json` | `[1].window.center_m[0]` | 0.0060 m |
| `holdmydewar trace examples/square_plates.json` | `net_absorbed_w` | 0.91704 W |
| `holdmydewar trace examples/pinhole.json` | `net_absorbed_w` | 5.3964e-9 W |
| `holdmydewar trace examples/aperture.json` | `net_absorbed_w` | 2.4747e-4 W |
| `holdmydewar trace examples/spheres.json` | `net_absorbed_w` | 0.10614 W |
| `holdmydewar exchange examples/shells.json` | `net_absorbed_w.mass` | 0.10621 W |
| `holdmydewar coupled examples/coupled.json` | `parts.bar.maximum_k` | 9.100 K |
| `holdmydewar coupled-batch examples/coupled_batch.json` | `[1].parts.bar.maximum_k` | 7.100 K |

The [square plates](square_plates.json) show how to specify a surface with triangles. [Compare the heat load with the analytical result](../docs/rays.md#check-the-heat-load-between-square-plates).

The [pinhole](pinhole.json) has a direct path to the room. Reflected radiation also goes through the [offset apertures](aperture.json). The [spherical receiver](spheres.json) and [concentric shells](shells.json) give two estimates of the same heat load. The small difference comes from ray sampling.

The [heated bar](coupled.json) exchanges radiation with the room. In the second [material case](coupled_batch.json), the thermal conductivity doubles. The maximum temperature decreases by 2 K.

## Python studies

For the settings and their units, add `--help` to a command.

| Command | Expected result |
|---|---|
| `python python/contact_strip.py` | The heater temperature is 4.1587 K. |
| `python python/heated_part.py` | The mean bar temperature is 3.1166 K. |
| `python python/radiation_strip.py --center-mm 90` | The mean tip temperature is 4.4754 K. |
| `python python/shield_span.py` | For a 10 m span and a uniform load, `center_k` is 57.1344 K. |
| `python python/coatings.py` | In the first data row, `mass_k` is 3.2412 K. |

See [mesh refinement](../docs/contacts.md#mesh-convergence), [internal heating](../docs/mesh.md#combine-internal-heat-and-radiation) and [aperture position](../docs/coupled.md#move-an-aperture) for the first three studies.

### Change the shield span

In the [shield study](../python/shield_span.py), specify one or more distances between the supports in meters.

```sh
python python/shield_span.py --span-m 12
```

For 64 segments and a uniform heat flux, `center_k` is 64.4635 K. Each support removes 18 W.

### Compare surface finishes

The [coating study](../python/coatings.py) compares six pairs of emissivities at two mount conductances. To estimate the effect of ray sampling, increase the ray count.

```sh
python python/coatings.py --rays 65536
```

The first row gives `mass_k` = 3.2412 K. The standard error of the exchange area, `gap_se_m2`, decreases from 1.553e-5 m² to 1.100e-5 m².

## Reference calculations

The [CERN example](cern.rs) gives the heat load per meter. See [Verification](../docs/validation.md) for the reference values and [Performance](../docs/validation.md#performance) for the timing tests.
