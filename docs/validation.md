# Verification

Start with the analytical tests. Then run the checks for the model that you use. Each comparison uses one of three references.

| Reference | What the comparison checks |
|---|---|
| Analytical solution | Heat flow, temperature, sign and units for a known geometry |
| Independent calculation | Agreement between two numerical solutions of the same equations |
| Published result | Agreement with the stated inputs and assumptions of a reference case |

See [Thermal contact verification](contact-validation.md) and [Local radiation verification](coupled-validation.md) for the finite element benchmarks. The tables identify the published results separately from the holdmydewar calculations.

## Set up the development environment

Use a Git checkout for development. Run the commands from the repository root.

1. Install [rustup](https://rustup.rs/).
2. Install [uv](https://docs.astral.sh/uv/getting-started/installation/).
3. Install a C++ compiler and [CMake](https://cmake.org/download/) 3.24 or later.
4. Create the environment with Python 3.12 or later.

   ```sh
   uv sync --locked
   ```

5. Install the Git hooks for this checkout.

   ```sh
   uv run --locked prek install
   ```

The [toolchain file](../rust-toolchain.toml) selects the development compiler, Clippy and rustfmt for this checkout.
The [minimum Rust version](../development/checks.md#rust-version-support) for a source build is 1.90. The wheel includes the solver and Embree. You can install it without a compiler.
For source builds, see [Build the ray search](../development/checks.md#build-the-ray-search).

The hooks check the input files, the lock file and the code. Ruff checks Python code and formatting. ty checks Python types. Clippy and rustfmt check Rust code.

To check all tracked files, run `uv run --locked prek run --all-files`.

For the Rust library reference, run `cargo doc --no-deps --locked --open`.

## Run the checks

Run the standard checks from the repository root.

```sh
uv run --locked --only-dev python scripts/check.py
```

The [check script](../scripts/check.py) starts with the analytical tests. It checks the Rust code and builds the release executable.
The Python tests and the [example library](../examples/README.md) use this executable.
The last check compares each example result with the displayed value and unit.

To repeat one group of checks, select the applicable command.

| Group | Command from the repository root |
|---|---|
| Python code, types and tool configuration | `uv run --locked --only-dev python scripts/check.py --only quality` |
| Rust tests, formatting, Clippy and library documentation | `uv run --locked --only-dev python scripts/check.py --only rust` |
| Python interface, command line and examples | `uv run --locked --only-dev python scripts/check.py --only interfaces` |
| Independent numerical and published reference cases | `uv run --locked --only-group validation python scripts/check.py --only references` |

To include the independent calculations and published cases, run the full set.

```sh
uv run --locked --only-dev python scripts/check.py --full
```

### Check the Python package

```sh
uv run --locked --only-dev python scripts/check_package.py --python 3.12 3.13 3.14 3.15
```

The [package check](../scripts/check_package.py) builds the source archive and wheel. It installs the wheel in a clean environment for each Python version. The command must give 4 W for the bar. The Python example in the README must give 2.900 K and 3.300 K.

The check runs the [command examples](../examples/README.md) with the installed solver.
Add `--reports radiation.json` to save the complete `trace` and `exchange` results.
The file also contains the [reflective enclosure](../development/checks.md#compare-the-installed-searches) and [reflective shell](coupled-validation.md#reflections-and-uncertainty) results.
For the same release, compare these files on each platform. The results must agree exactly.

The check compares the complete [square plate](rays.md#check-the-heat-load-between-square-plates) reports from the default, Embree and Rust searches.
The installed command and the Python interface must give the same results. The heat load must agree with the analytical value within 9 mW.

The script saves the two files in `dist/` after all checks pass.

## Independent checks

### Heat balance and cooler performance

| Test | Reference or acceptance criterion |
|---|---|
| [Conduction](../tests/analytical.rs) | A two-section rod with k = 2T gives a junction temperature of √208 K and a heat flow of 3.84 W. |
| [Weak support](../tests/analytical.rs) | A 1 W heater and a 1 W cooler balance each other. In either link order, the support temperature must agree with the bath temperature within 10⁻⁸ K. |
| [Small temperature drop](../tests/analytical.rs) | A joint with a conductance of 10⁶ W/K transfers 10 nW to a bath at 300 K. The relative error must stay below 10⁻¹². |
| [Heat storage](../tests/analytical.rs) | A 0.1 W heater supplies 0.1 J in 1 s. With a heat capacity of 100 J/K, the temperature must increase by 0.001 K. The tolerance is 7 × 10⁻¹⁴ K. |
| [Transient stage load](../tests/load_maps.rs) | A 1 W increase in applied power heats the first stage. At each 0.001 s step, the error in stored power must stay below 10⁻¹¹ W. |
| [Heat leak at constant applied power](../tests/coolers.rs) | A stage starts at 41 K with a 1 W heater. A link to a 42 K wall supplies additional heat. For the cooling curve and both map formats, the relative error in stored power must stay below 10⁻¹². |
| [Heat transfer laws](../tests/physics.rs) | Series and parallel paths, gas conduction, insulation, electrical conductors and cooler overload |
| [Cooling powers at specified temperatures](../tests/coolers.rs) | 25 analytical temperature pairs on and between grid lines |
| [Temperatures at specified heat loads](../tests/load_maps.rs) | 49 analytical operating points and a shield with a payload |
| [Mixed conduction and radiation](../python/test_balances.py) | 1000 cases against independent bisection. Limits of 2 × 10⁻⁸ K and 2 × 10⁻¹¹ W |
| [Series paths](../python/test_balances.py) | 384 checks with 3 to 32 heated parts. The sum of the downstream loads gives each heat flow. Limits of 2 × 10⁻⁸ K and 2 × 10⁻¹¹ W |
| [Two-stage systems](../python/test_balances.py) | 1536 systems with specified temperature drops. Limits of 10⁻⁸ K and 2 × 10⁻¹¹ W |
| [Parameter studies](../tests/sweep.rs) | A heater gives T = T_bath + Q/G. The [CSV tests](../python/test_sweep.py) compare the case numbers and errors. |
| [Uncertainty analysis](uncertainty-validation.md) | Means, standard deviations, percentiles, correlations and limit checks for analytical heat balances |
| [Input checks](../tests/validation.rs) | Temperatures outside the material range, missing heat paths, invalid tables and incomplete transient inputs |
| [Command interface](../tests/cli.rs) | Example files, result order, heat flow signs and invalid input |

A body with heat capacity C = cT radiates to a 0 K enclosure. The exact solution is T⁻² = T₀⁻² + 2σAt/c. The test ends when the exact temperature decreases from 100 K to 50 K. With 1024 steps, the error must be less than 0.03 K. The error must decrease by more than 49% from 512 to 1024 steps.

### Cooldown to 10 K

The [cooldown example](physics.md#select-a-time-step-for-a-target-temperature) has a conductance G of 0.08 W/K and a load of 0.01 W. At equilibrium, Tₑ = 4 K + 0.01 W / G = 4.125 K.

Between two points in the heat capacity table, C(T) = aT + b. Integration of the heat balance from T₁ to T₂ gives the elapsed time.

```text
Δt = [a (T₁ − T₂) + (a Tₑ + b) ln((T₁ − Tₑ)/(T₂ − Tₑ))] / G
```

| Temperature interval | a (J/K²) | b (J/K) | Elapsed time |
|---|---:|---:|---:|
| 50 K to 30 K | 0.04 | 0 | 11.181076 s |
| 30 K to 10 K | 0.05 | −0.3 | 10.762612 s |
| Total | | | **21.943688 s** |

The [test](../python/test_examples.py) compares seven time steps with this solution. The error must decrease each time the test halves the time step. At a time step of 0.03125 s, the error must be less than 0.05 s.

### Heat conduction in solids

The [mesh tests](../tests/mesh.rs) compare the shape factor of a rotated bar with A/L. The tolerance is 2 × 10⁻¹⁰ m. For a quarter cylinder with radii a and b, the result approaches πL/[2 ln(b/a)] within 0.1%.

For k = 2T, the square of temperature changes linearly along a bar without internal heat. The test flux is −3840 W/m². A separate uniform heat source gives a peak temperature of √46 K. The [heated part test](../python/test_heated_part.py) checks a combined surface and volume load.

To compare the mesh solution with a separate finite element calculation, run the [field check](../scripts/check_fields.py) with `uv`.

```sh
uv run --locked python scripts/check_fields.py
```

The check compares two methods of field recovery on 24 distorted parts. The parts have zero, one or two clamps.

| Quantity | Largest absolute difference | Limit |
|---|---:|---:|
| Vertex temperature | 1.78 × 10⁻¹¹ K | 2 × 10⁻⁷ K |
| Heat flux component | 8.05 × 10⁻⁹ W/m² | 2 × 10⁻⁴ W/m² |
| Terminal power | 1.20 × 10⁻¹² W | 2 × 10⁻⁷ W |

### STEP import

The [import check](../scripts/check_gmsh.py) creates a STEP file for a bar of 100 mm × 20 mm × 50 mm. Gmsh reads the file and generates a tetrahedral mesh. The check uses MSH 2.2 and 4.1 in text and binary formats.

```sh
uv run --locked python scripts/check_gmsh.py
```

The cold end stays at 4 K. The warm end receives 4 W through an isothermal face or as a uniform heat flux. The other faces are insulated. The thermal conductivity is 10 W/(m K).

| Quantity | Analytical result | Absolute tolerance |
|---|---:|---:|
| Temperature at distance x in meters from the cold end | 4 K + (400 K/m) x | 2 × 10⁻⁷ K |
| Heat flux along the x-axis | −4000 W/m² | 2 × 10⁻⁴ W/m² |
| Heat load on the bath | +4 W | 10⁻⁸ W |

### Radiation exchange

The [ray tests](../tests/rays.rs) use equal parallel disks with a separation of one radius. The direct view factor is (3 − √5)/2. The result must agree within five estimated standard errors.

The [exchange tests](../tests/exchange.rs) compare spheres and facing disks with analytical exchange areas. The tolerance includes five standard errors and the limit for incomplete paths. A [closed cavity](../tests/analytical.rs) with equal plates provides a separate check. For emissivity ε and mutual view factor F, the exchange area per unit area is 1/[2(1−ε)/ε + 1/F].

## Aperture sampling

```sh
cargo test --locked --test apertures
RAYON_NUM_THREADS=4 uv run --locked python scripts/check_apertures.py --full
```

The [aperture tests](../tests/apertures.rs) include offset stops, a tilted slit, a perforated mesh, a plug and a mirror. A closed physical aperture must block radiation even if the sampling region remains. A [network check](../python/test_holdmydewar.py) uses the pinhole links to recover a 5 K equilibrium.

The [seed study](../scripts/check_apertures.py) compares independent runs. The first two rows give net heat. The remaining rows give dimensionless view factors. A zero count gives the number of runs in which no ray found the path.

| Case | Histories per seed | Seeds | Reference | Mean | Zero count |
|---|---:|---:|---:|---:|---:|
| Pinhole, cosine sampling | 100000 | 64 | 5.39642537 nW | 4.42679060 nW | 47 |
| Pinhole, importance sampling | 100000 | 64 | 5.39642537 nW | 5.39642537 nW | 0 |
| Two pinholes and a wide disk | 16384 | 64 | 1.000000 × 10⁻¹⁶ | 1.00254 × 10⁻¹⁶ | 0 |
| Circular plug clearance | 32768 | 64 | 7.993568 × 10⁻¹⁰ | 7.994586 × 10⁻¹⁰ | 0 |
| Three offset disks | 65536 | 64 | 1.653821 × 10⁻¹² | 1.653716 × 10⁻¹² | 0 |
| Offset/radius = 1.0004 | 1048576 | 128 | 1.892937 × 10⁻⁹ | 1.893269 × 10⁻⁹ | 0 |
| Offset/radius = 1.001 | 1048576 | 128 | 5.299985 × 10⁻¹⁰ | 5.300042 × 10⁻¹⁰ | 0 |

The two-pinhole reference uses reciprocity between the stops and the receiver. The plug reference uses the difference between two coaxial disk factors. For three disks, an independent integral of the visible angle checks the area of the common opening.

For the [offset apertures](../examples/aperture.json), independent area integration gives a direct view factor of 0.00986089484. The corresponding value for partially overlapping square stops is 0.03540125776.

### Precision per unit time

The reflective aperture case uses seeds 3334 through 3381 for each method.
The table gives the median time for three runs of all 48 seeds, including process startup.
The tests used an Apple M1 Pro, four worker threads and a Rust 1.90.0 release build.

| Sampling | Histories per seed | Mean net heat | Standard deviation across seeds | Total time |
|---|---:|---:|---:|---:|
| Cosine | 131072 | 247.990 µW | 5.11 µW | 5.62 s |
| Importance sampling | 16384 | 247.442 µW | 1.56 µW | 4.17 s |

The means agree within sampling uncertainty. For this geometry, importance sampling decreased the standard deviation by a factor of 3.3. See [Aperture accuracy](aperture-sampling.md) for the checks on a zero result.

## Low-temperature copper

The [material tests](../tests/references.rs) compare the [NIST fits](physics.md#material-inputs) at 20 K and integrate conductivity over each equation range. The independent calculation uses adaptive Gauss–Kronrod integration. The relative numerical tolerance is 10⁻¹¹.

An additional check uses Simpson integration on a logarithmic temperature scale. It compares heat flow in both directions for eight material models. The temperature differences include 2 × 10⁻¹⁰ K. The relative tolerance is 10⁻¹¹.

For `hust_copper`, the residual term is β/T, where β = ρᵢ(273 K)/[L₀ (RRR − 1)]. The Lorenz number L₀ is 2.443 × 10⁻⁸ W Ω/K². The correction W_c uses ln(T/87)/0.45 in the middle Gaussian. [Hust and Lankford, NBSIR 84-3007](https://nvlpubs.nist.gov/nistpubs/Legacy/IR/nbsir84-3007.pdf#page=12)

The published coefficients differ. The 1984 report gives 15.4 nΩ m and P₆ = 1.765. The later handbook gives 15.5 nΩ m, β ≈ 0.634/RRR and P₆ = 1.756. [NBSIR 84-3007, table 2.4.1](https://nvlpubs.nist.gov/nistpubs/Legacy/IR/nbsir84-3007.pdf#page=34) · [NIST Monograph 177, page 7-16](https://nvlpubs.nist.gov/nistpubs/Legacy/MONO/nistmonograph177.pdf#page=246)

holdmydewar uses **15.5 nΩ m, RRR − 1 and P₆ = 1.765**. This combination gives the closest agreement with the original table. Of 150 entries, 147 agree within 0.5 W/(m K). The largest difference is less than 0.524 W/(m K). The tests retain 50 points, including the three larger differences.

The [original measurements](https://nvlpubs.nist.gov/nistpubs/Legacy/IR/nbsir84-3007.pdf#page=29) differ from the correlation by up to approximately 15%. Use measured link data when the design margin is smaller than the material uncertainty.

## CERN worked examples

```sh
cargo run --locked --release --example cern
```

The [example](../examples/cern.rs) uses the dimensions and surface properties in [Parma, *Cryostat Design*, Appendix A](https://doi.org/10.5170/CERN-2014-005.353). Each load is for one meter of length.

| Part | Diameter | Temperature | Emissivity |
|---|---:|---:|---:|
| Cold mass | 0.6 m | 2 K | 0.12 bare, 0.06 with foil |
| Shield | 0.8 m | 80 K | 0.10 |
| Vessel | 1.0 m | 293 K | 0.20 |

| Heat path | holdmydewar (W/m) | Published (W/m) |
|---|---:|---:|
| Vessel to bare cold mass | 73.3920 | 63 |
| Vessel to foil | 41.3151 | 40 |
| Shield to bare cold mass | 0.29025 | 0.26 |
| Shield to foil | 0.18696 | 0.18 |
| Vessel to shield | 79.1276 | 79 |
| 30 layers on the shield | 2.67409 | 3.0 |
| Helium at 0.001 Pa | 0.14737 | 0.15 |
| Helium at 0.1 Pa | 14.7372 | 15 |

Some published radiation loads differ by more than rounding. For the first row, the stated inputs give σ π(0.6)(293⁴ − 2⁴) / [1/0.12 + 0.6(1/0.20 − 1)] = 73.392 W/m. The tests use the analytical expression.

For the blanket, holdmydewar uses equation 30 at 293 K and 80 K. The appendix uses a rounded heat flux of 1.2 W/m² from a 290 K example. For helium, the comparison uses Ω = 2.13 W/(m² Pa K) and accommodation coefficients of 1 and 0.4. The higher pressure assumes free molecular flow.

A 1 cm² opening faces a blackbody at 293 K with a view factor of 1. Equation 21 gives 41.79 mW at a cold receiver. The adjacent estimate is approximately 10 mW. The [radiation model](physics.md#thermal-radiation) uses the specified exchange area.

## Ekin dipper probe and pressed joint

```sh
holdmydewar solve examples/ekin.json
```

The [probe](../examples/ekin.json) has three passive paths of length 1.5 m between 300 K and 4 K. The reference is J. W. Ekin, *Experimental Techniques for Low-Temperature Measurements* (2006), section 2.9.1 and appendix A2.1.

| Path | Input | Load at bath |
|---|---|---:|
| Stainless steel tube | Mean diameter 20 mm, wall 0.4 mm, integral 3060 W/m | 51.271 mW |
| Instrument wires | 20 copper wires of 0.0127 mm² each, integral 162000 W/m | 27.432 mW |
| Thermometer wires | 8 wires of the same area, integral 5160 W/m for constantan in place of phosphor bronze | 0.350 mW |
| Current leads | Pair load of 0.5 A × 84 mW/A from equation 2.16a | 42.000 mW |
| Total | Published estimate of approximately 0.12 W | **121.052 mW** |

The model uses the specified current lead load for 290 K to 4 K. The other three loads use conductivity integrals in W/m. Equation 2.17 gives a helium loss of 0.1695 L/h at 1.4 L/Wh.

For a pressed copper joint, section 2.6.3 gives 0.01 W/K at 4.2 K and 445 N. The [contact test](../tests/references.rs) uses an exponent of 1.3 from 1 K to 4.2 K. At 222 N, the differential conductance is approximately 0.005 W/K.

## Kurpiers shield gradients and heat flux

[Kurpiers, *Quantum Networks with Superconducting Circuits*](https://doi.org/10.3929/ethz-b-000378338), sections 3.1.6 and 3.1.7, gives two reference estimates.

| Case | holdmydewar | Published |
|---|---:|---:|
| Copper rod at 5 K, length 0.5 m, area 330 mm², RRR 100 | 0.517 W/K | 0.5 W/K |
| Concentric cylinders at 80 K and 4 K, emissivities 0.2, area ratio 0.75 | 0.290 W/m² | 0.3 W/m² |

The [shield example](../python/shield_span.py) uses the 3 mm wall, RRR 150 and spans in section 3.3.5. The comparison fixes each end at 45 K and uses a perimeter of 1 m.

```sh
python python/shield_span.py
```

For uniform heat flux ψ, the conductivity integral from the end to position x is ψ x (L − x)/(2d). Here L is the span and d is the wall thickness. The second model uses a variable heat flux of 3 [1 − (T/295 K)⁴] W/m².

| Span | Center at 3 W/m² | Center at variable flux | Load per end at variable flux |
|---|---:|---:|---:|
| 10 m | 57.1344 K | 57.1161 K | 14.9843 W |
| 15 m | 81.5255 K | 81.3049 K | 22.4298 W |

The table uses 64 segments. The change from 32 to 64 segments is less than 0.001 K at the center.

## Performance

```sh
RAYON_NUM_THREADS=4 cargo run --release --locked --example benchmark
RAYON_NUM_THREADS=10 cargo run --release --locked --example benchmark
```

The [benchmark](../examples/benchmark.rs) gives the median time of five runs after one warm-up run. The table gives the median of three such measurements on an Apple M1 Pro with a Rust 1.90.0 release build. The times exclude file access, JSON input and process startup.

The two-stage sweep uses eight values for each of the four [operating parameters](../examples/operating_range.json).
The transient study varies the [heater power](../examples/uncertainty.json). Each case uses 16384 time steps of 1/1024 s and records the final heater temperature.
Both timings include the calculation with the nominal inputs. The case counts exclude this calculation.

| Calculation | Work per run | 4 threads | 10 threads |
|---|---:|---:|---:|
| Five-node network, serial | 5000 solutions | 30.83 ms | 30.64 ms |
| Five-node network, parallel | 5000 solutions | 9.12 ms | 5.42 ms |
| Two-stage parameter sweep | 4096 cases | 7.98 ms | 5.54 ms |
| Transient uncertainty | 32 cases | 18.74 ms | 10.83 ms |
| Pinhole, cosine | 100000 histories | 1.84 ms | 1.58 ms |
| Pinhole, importance sampling | 100000 histories | 3.99 ms | 2.98 ms |
| Reflective bench, cosine | 250000 histories | 178.13 ms | 105.64 ms |
| Reflective bench, importance sampling | 250000 histories | 1130.83 ms | 619.95 ms |
| 256 tiles on one node | 250000 histories | 23.54 ms | 13.21 ms |
| 256 tiles on separate nodes | 250000 histories | 22.49 ms | 12.22 ms |

Importance sampling can increase the number of intersections per ray history. Compare [precision per unit time](#precision-per-unit-time) when you select a method for a small opening.
