# Thermal networks

A thermal network describes how heat enters a cryostat and reaches the cryocooler. Each node represents a part at one temperature. A link specifies the heat transfer between two nodes.

In the [sensor example](../README.md#compare-two-sensor-mounts), heat flows from the sensor to the cold plate through the mount. The sensor and plate are nodes. The mount is a link. If you also need the temperature distribution in the mount, use a [finite element model](mesh.md).

A fixed temperature lets you calculate the heat load at that temperature. To predict the temperature under load, supply the [cooling power of the cryocooler](#cryocooler-performance).

## Calculate a heat balance

1. Open the [cryostat model](../examples/cryostat.json).
2. Find the `stage` node and its `power_w` value of 0.005 W.
3. Calculate the steady-state temperatures.

   ```sh
   holdmydewar solve examples/cryostat.json
   ```

4. Compare the results with this table.

   | Result field | Expected value | Interpretation |
   |---|---:|---|
   | `nodes.stage.temperature_k` | 4.760 K | Temperature under the 5 mW load |
   | `nodes.lid.load_w` | 0.009920 W | Power that the bath must remove at 4.2 K |
   | `nodes.finger.removed_w` | 0.5511 W | Power that the cryocooler removes at 32.756 K |

5. Compare the required bath power with the available cooling capacity at 4.2 K.

## Boundary conditions and heat balance

The `nodes` array specifies the temperatures, heat loads and cooling conditions. The `links` array specifies the heat transfer between nodes. Give each node and each link a unique `name`.

| Node field | Use |
|---|---|
| `fixed_k` | Temperature of a bath or other fixed boundary in K |
| `initial_k` | Initial estimate for a steady calculation or initial temperature for a transient, in K |
| `power_w` | External power in W. Positive power supplies heat. The default is 0 W. |
| `cooler` | Cooling power as an array of `[K, W]` pairs |
| `capacity_j_per_k` | Heat capacity of the complete part in J/K or an array of `[K, J/K]` pairs |

Specify either `fixed_k` or `initial_k` for each node. For a stage in `load_maps`, do not set these fields. At steady state, each part must have a thermal connection to a cryocooler or a fixed temperature boundary.

Each link has `name`, `from`, `to` and `law` fields. A positive `heat_w` shows flow from `from` to `to`. In the equations below, Δf means f(T_from) − f(T_to).

```text
load_w      = applied_w + incoming power − outgoing power
residual_w  = load_w − removed_w − stored_w
imbalance_w = sum of (applied_w − removed_w − stored_w) for all nodes
```

A positive `removed_w` shows heat removal. A negative value shows a heat supply. At steady state, a shield can have zero net heat flow even when it absorbs several watts. Read `heat_w` on each link to find these heat flows.

### Convergence criteria

Examine `max_residual_w` for the largest error at a node. Examine `imbalance_w` for the error across the network. Errors at different nodes can cancel in the total.

At high conductance, both ends of a joint can have the same displayed temperature. Use `heat_w` to read the heat flow through the joint. For a short time step, use `stored_w` to read the rate of change of stored energy.

| Field in `options` | Default | Function |
|---|---:|---|
| `tolerance_w` | 1e-11 W | Limit on the heat balance error and the correction to each stage load |
| `tolerance_k` | 1e-8 K | Limit on the temperature correction |
| `max_iterations` | 100 | Maximum number of iterations |

If the network does not converge, examine the thermal connections. Then compare the temperatures with the material and cryocooler limits. For a weak link, a small power error can cause a large temperature error.

## Cryocooler performance

In a two-stage cryocooler, a change in the heat load on the first stage can change the temperature of the second stage. A performance map relates both stage temperatures to both heat loads.

Select the model that corresponds to the available data.

| Available data | Model | Required input |
|---|---|---|
| Cooling power at specified temperatures on one stage | `cooler` | Pairs of temperature and power. The values in each column must increase. |
| Cooling powers at pairs of stage temperatures | `cooler_maps` | `first_k`, `second_k` and `capacity_w` |
| Stage temperatures at pairs of heat loads | `load_maps` | `first_w`, `second_w` and `temperature_k` |

Each two-stage map has two names in `nodes`, in stage order. The first axis selects a row. The second axis selects a column. Each cell contains the two output values in stage order.

The axes must increase strictly. Specify two or more values on each axis. Supply nonnegative powers and a complete rectangular grid. holdmydewar uses bilinear interpolation inside this grid.

Each stage output must increase with its own input. The other stage can increase or decrease the output. holdmydewar rejects a cell if the determinant of the map Jacobian is zero or negative. If this occurs, compare the stage names, axes and values with the source data.

For `cooler_maps`, set `initial_k` in the range of each axis. In the [cooling power example](../examples/refrigerator.json), loads of 10.4 W and 0.5 W give 50 K and 5 K.

### Stage temperatures from applied loads

The [sensor example](../examples/base_temperatures.json) gives the temperatures of both stages for each pair of heat loads. The chamber stays at 295 K. A clamp connects the shield to the first stage. A thermal link connects the cold plate to the second stage. A mount connects the sensor to the cold plate.

1. Select cryocooler data for the compressor, frequency and installation conditions of the design.
2. For each load pair, enter one row in the [CSV file](../examples/cooler_map.csv).
3. Keep the column order `first_w,second_w,first_k,second_k`.
4. In the network, give each stage the name that you use with `--nodes`.
5. Remove `fixed_k`, `initial_k` and `cooler` from these two nodes.
6. Include the heat from supports, wires, contacts, radiation and devices.
7. For a base temperature calculation, set optional heater powers to zero.
8. Run the calculation.

   ```sh
   python python/base_temperatures.py --network examples/base_temperatures.json \
       --csv examples/cooler_map.csv --nodes first second
   ```

| Node | Temperature | Power that the cryocooler removes |
|---|---:|---:|
| `first` | 25.840 K | 9.5724 W |
| `second` | 2.517 K | 0.03545 W |

The plate temperature is 2.679 K. The sensor temperature is 2.890 K. The sensor dissipates 3 mW. Radiation through the aperture adds approximately 0.172 mW. With a mount conductance of 0.015 W/K, this load gives a temperature difference of 0.211 K.

The CSV data replace the map with the same ordered pair of stage names. If the pair is new, the program adds a map. Use `--save-model` with a new file name to save the complete network.

A single rated load does not define a map. If the operating point lies outside the data, supply a larger grid. If the grid is coarse near the operating point, add measurements in that region.

The default initial loads are the first values on the two axes. Use `initial_w` on the map or `--initial-w` with `--csv` to select a different pair. For a transient, this pair sets the initial stage temperatures. Compare these temperatures with the limits for all attached conductors.

### Ranges for uncertain inputs

The [parameter file](../examples/operating_range.json) varies shield emissivity, plate power and two conductances. Three values for each input give 81 cases.

```sh
python python/base_temperatures.py --sweep examples/operating_range.json
```

| Temperature | Minimum | Case | Maximum | Case |
|---|---:|---:|---:|---:|
| Second stage | 2.410 K | 54 | 2.786 K | 26 |
| Sensor | 2.514 K | 62 | 4.781 K | 18 |

The maximum sensor temperature and maximum second stage temperature occur in different cases. Use `--rows` for the input values and results in CSV format. Use `--json` for the full heat balances.

Each axis has a unique `name`, a `path` to one numeric field and a list of `values`. A path can select an array item by name or by zero-based index. The last axis changes fastest. The [heater sweep](../examples/sweep.json) shows the input for the `sweep` command.

The range includes only the cases that have a solution. Examine `nominal`, `solved` and `failed` before you use the range. For a case without a solution, the report gives its index, inputs and error message. The Python example returns exit code 1 if the nominal model or a grid case has no solution.

For specified combinations of inputs, use [a batch of networks](../examples/batch.json). For input distributions or a common calibration factor, use [uncertainty analysis](uncertainty.md). If the geometry or finish changes, calculate the radiation exchange areas again.

## Conduction and interfaces

A `solid` link has a `geometry` and a `material`. For a shape factor S in meters, the heat flow is Q = S ∫ k(T) dT. The lower limit is the temperature at `to`. The upper limit is the temperature at `from`.

| `geometry.kind` | Input | Shape factor S |
|---|---|---|
| `rod` | `area_m2` (A), `length_m` (L) | A/L |
| `axial_tube` | `inner_radius_m` (a), `outer_radius_m` (b), `length_m` (L) | π(b² − a²)/L |
| `radial_cylinder` | Same dimensions, insulated ends | 2πL/ln(b/a) |
| `radial_sphere` | `inner_radius_m`, `outer_radius_m` | 4πab/(b − a) |
| `shape_factor` | `factor_m` | Specified S |

Divide the path at each thermal intercept, joint, heat source or change of material. For a part with several terminals, use [heat conduction in solids](mesh.md). The shape factors assume steady conduction with scalar conductivity. [Parma, equations 5–16](https://doi.org/10.5170/CERN-2014-005.353)

| `law.kind` | Input | Heat flow |
|---|---|---|
| `conductance` | `w_per_k` | G ΔT |
| `resistance` | `k_per_w` | ΔT/R |
| `contact` | `area_m2`, `h_w_m2k` | h A ΔT |
| `power_contact` | `g_ref_w_per_k`, `temperature`, optional `force_ratio` | ∫ G(T) dT |
| `wiedemann_franz` | `resistance_ohm`, `lorenz_w_ohm_k2` | L₀ Δ(T²)/(2 Rₑ) |

The Wiedemann–Franz law assumes electronic heat transport, constant electrical resistance and a constant Lorenz number. If the conductor carries current, add Joule heat separately. For a uniform heat source, apply half of the power in each segment to each of its ends.

### Temperature-dependent contacts

Use `power_contact` for the differential conductance of a complete joint. The [strap example](../examples/copper_strap.json) specifies 0.2 W/K at 4 K. The conductance increases in proportion to temperature.

```text
G(T) = G_ref f (T/T_ref)ⁿ
Q    = [T_from G(T_from) − T_to G(T_to)] / (n + 1)
```

Set `t_ref_k`, `exponent`, `min_k` and `max_k` in `temperature`. The exponent must be nonnegative. The two end temperatures and the reference temperature must stay in the specified range.

The default `force_ratio` (f) is 1. Use F/F_ref only if the conductance increases in proportion to the clamp force. For a joint with a temperature gradient along the face, use [thermal contacts](contacts.md).

### Material inputs

Select a material with `kind`. Compare each end temperature with the material limits. In the table, RRR is the residual resistivity ratio.

| `kind` | Inputs or temperature range | Conductivity model |
|---|---|---|
| `constant` | Positive `k_w_mk` | Constant in W/(m K) |
| `power` | `k_ref_w_mk`, `t_ref_k`, nonnegative `exponent` | k_ref (T/T_ref)ⁿ |
| `table` | `points` in K and W/(m K) | Linear interpolation of positive conductivity values |
| `integral_table` | `points` in K and W/m | Monotone cubic interpolation of ∫k dT |
| `ofhc` | 4–300 K, `rrr` of 50, 100, 150, 300 or 500 | [NIST oxygen-free copper](https://trc.nist.gov/cryogenics/materials/OFHC%20Copper/OFHC_Copper_rev1.htm) |
| `hust_copper` | 1–300 K, `rrr_273` from 20 to 3000 | [Hust–Lankford bulk copper](#bulk-copper-below-4-k) |
| `effective_copper` | 4–300 K, 0 < `rrr` ≤ 500 | Estimated thermal resistivity between or below the NIST curves |
| `aluminum6061` | Equation 1–300 K, data 4–300 K | [NIST 6061-T6](https://trc.nist.gov/cryogenics/materials/6061%20Aluminum/6061_T6Aluminum_rev.htm) |
| `stainless304` | Equation 1–300 K, data 4–300 K | [NIST 304 stainless steel](https://trc.nist.gov/cryogenics/materials/304Stainless/304Stainless_rev.htm) |
| `beryllium_copper` | Equation 1–120 K, data 2–80 K | [NIST beryllium copper](https://trc.nist.gov/cryogenics/materials/Beryllium%20Copper/BerylliumCopper_rev.htm) |
| `g10_normal`, `g10_warp` | Normal 10–300 K, warp 12–300 K | [NIST G-10 CR](https://trc.nist.gov/cryogenics/materials/G-10%20CR%20Fiberglass%20Epoxy/G10CRFiberglassEpoxy_rev.htm) |
| `hold_above` | `base` and `max_k` | Constant conductivity from the upper limit of `base` to `max_k` |

Select the G-10 direction that agrees with the heat path. A solid mesh uses one scalar conductivity in all directions.

For a table, put the temperatures in strictly increasing order. For an integral table, the second column must also increase strictly. Two points give only the mean conductivity over the interval. Add intermediate points if a thermal intercept divides the interval.

To get conductivity and its integral, run the [copper example](../examples/material.json).

```sh
holdmydewar material examples/material.json
```

At 5 K, `k_w_mk` is 783.21 W/(m K). The integral from 4 K to 5 K is 712.00 W/m. The default `reference_k` is the first temperature in `temperatures_k`. Temperatures below the reference give negative integrals.

For `effective_copper` between RRR 50 and 500, holdmydewar interpolates 1/k against 1/RRR. Below RRR 50, it uses this approximation with r = RRR.

```text
1/k_eff(T,r) = 1/k_50(T) + 1.70e-8 (1/r − 1/50) / (2.44e-8 T)
```

### Bulk copper below 4 K

Use `hust_copper` for bulk copper down to 1 K. The input `rrr_273` is the resistivity at 273 K divided by the residual resistivity. The primary data cover ratios of approximately 20 to 1800. [Hust and Lankford, NBSIR 84-3007, pages 15–23](https://nvlpubs.nist.gov/nistpubs/Legacy/IR/nbsir84-3007.pdf#page=21)

```sh
python python/base_temperatures.py --network examples/copper_strap.json
```

The second stage removes 0.125 W at 2.475 K. The joint raises the temperature to 2.669 K at the shoe. The 0.2 m strap carries 0.025 W from the payload at 2.900 K.

For a braid, use measured conductance for the complete assembly if available. Add only the resistances outside the measurement points. See [Copper verification](validation.md#low-temperature-copper).

## Thermal radiation

For a convex surface inside a larger surface, use `radiation`. Set `from` to the inner surface. The view factor from the inner surface to the outer surface must be 1.

| Surface | Area | Emissivity |
|---|---|---|
| Inner | `area_m2` (A₁) | `emissivity` (ε₁) |
| Outer | `other_area_m2` (A₂ ≥ A₁) | `other_emissivity` (ε₂) |

```text
B(x,y) = A₁ / [1/x + (A₁/A₂)(1/y − 1)]
Q = σ B(ε₁,ε₂) Δ(T⁴)
σ = 5.670374419 × 10⁻⁸ W/(m² K⁴)
```

This law includes diffuse reflection. [Parma, equations 23 and 27–29](https://doi.org/10.5170/CERN-2014-005.353)

For `effective_radiation`, supply `exchange_area_m2` in place of B. The exchange area includes geometry and emissivity. For an opening with a partial view or a reflective wall, calculate the area with [ray tracing](rays.md).

### Enclosures

The [enclosure example](../examples/enclosure.json) has two closed cavities. Each enclosure has a `name`, an ordered list of `surfaces` and a square `view_factors` matrix. Each surface has a node, area and emissivity.

The entry Fᵢⱼ is the fraction of radiation from surface i that hits surface j first. The diagonal gives the fraction that returns directly to the same surface. Each surface pair has a link `name[i,j]`.

1. Include each aperture as a surface.
2. Make sure that each factor is between 0 and 1.
3. Make sure that the sum of each row is 1 ± 1e-9.
4. Compare Aᵢ Fᵢⱼ with Aⱼ Fⱼᵢ. The relative tolerance for reciprocity is 1e-9.
5. Give each closed region at least one surface with nonzero emissivity.
6. Remove separate links for the same radiation paths.

## Residual gas and multilayer insulation

Use `gas` for free molecular heat transfer. Make sure that the mean free path is large relative to the gap. Use the same area convention as for radiation.

```text
Q = Ω p B(α₁,α₂) ΔT
```

Specify `accommodation`, `other_accommodation`, `pressure_pa` and `omega_w_m2_pa_k`. The [helium example](../examples/cryostat.json) uses Ω = 2.13 W/(m² Pa K). A pressure of 1 mbar equals 100 Pa. [Parma, equations 18–19 and table 4](https://doi.org/10.5170/CERN-2014-005.353)

Use `mli` for a blanket of multilayer insulation. Specify `area_m2`, the integer `layers` (N), `alpha_w_m2_k2` and `beta_w_m2_k4`.

```text
Q = A [β Δ(T⁴) + α Δ(T²)/2] / (N + 1)
```

The example uses the LHC blanket coefficients. Use data for the installed blanket if the compression, vacuum or seams differ. Include each heat path only once. [Parma, equation 30](https://doi.org/10.5170/CERN-2014-005.353)

## Transients

1. Set `capacity_j_per_k` for each free node. The heat capacity is the specific heat times the mass.
2. Set the initial temperatures or the initial load pair for each stage.
3. Specify the time step `dt_s` and the number of steps `steps`.
4. Run the [cooldown example](../examples/cooldown.json).

   ```sh
   holdmydewar transient examples/cooldown.json
   ```

The result contains one record per time step. After 30 steps of 2 s, the block temperature is 4.125 K. The bath removes 0.010 W. The field `stored_w` gives the rate of change of stored energy.

holdmydewar uses backward Euler integration with the heat capacity integral over each temperature change. Only free nodes store energy. The loads and fixed temperatures stay constant during a run. The top-level `options` replace the network settings.

### Select a time step for a target temperature

The [cooldown model](../examples/cooldown.json) starts at 50 K. The design target in this example is 10 K. Each calculation gives 4.125 K after 60 s. The time to 10 K depends on the time step.

1. Divide `dt_s` by two for each new calculation.
2. Multiply `steps` by two to keep the same total time.
3. Find the two successive temperatures on each side of 10 K.
4. Use linear interpolation to calculate the time at 10 K.
5. Compare the change in time with the tolerance for the design.

```sh
python - <<'PY'
import json
from pathlib import Path

import holdmydewar as hmd

case = json.loads(Path("examples/cooldown.json").read_text())
for factor in (1, 2, 4, 8, 16, 32, 64):
    dt = case["dt_s"] / factor
    states = hmd.transient(case["network"], dt, case["steps"] * factor)
    temperatures = [50.0] + [s["nodes"]["block"]["temperature_k"] for s in states]
    i = next(i for i, t in enumerate(temperatures) if t <= 10)
    hot, cold = temperatures[i - 1 : i + 1]
    time = dt * (i - 1 + (hot - 10) / (hot - cold))
    print(f"Step = {dt:g} s, time to 10 K = {time:.3f} s")
PY
```

| Time step | Time to 10 K |
|---:|---:|
| 2 s | 23.999 s |
| 1 s | 22.973 s |
| 0.5 s | 22.458 s |
| 0.25 s | 22.200 s |
| 0.125 s | 22.072 s |
| 0.0625 s | 22.008 s |
| 0.03125 s | 21.976 s |

For a tolerance of 0.05 s, use the last time step in this table. The last two times differ by 0.032 s. The [analytical solution](validation.md#cooldown-to-10-k) gives 21.944 s.
