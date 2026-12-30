# Local radiation verification

These checks compare [local radiation](coupled.md) with analytical solutions, an independent temperature field and published Abaqus and Ansys results. The commands run holdmydewar and the reference calculations. The vendor manuals supply the benchmark inputs and published values.

## Run the checks

Use the [development environment](validation.md#set-up-the-development-environment). Run these commands from the repository root.

```sh
cargo test --locked --test coupled
uv run --locked python -m unittest discover -s python -p test_coupled.py
uv run --locked python scripts/check_coupled_fields.py
RAYON_NUM_THREADS=6 uv run --locked python scripts/check_radiation.py --full
RAYON_NUM_THREADS=6 uv run --locked python scripts/benchmark_coupled.py --full --repeat 5
```

For a shorter [reference check](../scripts/check_radiation.py), run the script without `--full`. To use a different ray sample in the aperture study, specify `--seed` with `--full`. The [analytical calculations](../scripts/radiation_references.py) use independent integration and heat balances.

## Analytical checks

| Case | Reference result |
|---|---|
| Black triangle of 1 m² with vertices at 100 K, 200 K and 300 K | The integral of εσT⁴ gives 113.78551334 W to a 0 K environment. The tolerance is 10⁻¹² W before rounding. |
| [Radiating slab](../tests/coupled.rs) | The temperature profile is linear for constant conductivity. For k proportional to T, the square of temperature is linear. The tolerance is 10⁻⁷ K. |
| Floating plate | The fourth power of the plate temperature equals the exchange-area weighted mean of the fourth powers of the boundary temperatures. |
| [Narrow slit](../src/mesh/contact/coupled/planar/rectangle.rs) | The view factor lies between 1.634776698 × 10⁻¹⁷ and 1.634776700 × 10⁻¹⁷. |
| [Two-stage cooler](../python/test_coupled.py) | Stage loads of 3 W and 0.4 W give 36.4 K and 3.1 K. The joint and bar increase the exposed temperature to 9.1 K. |

The slit extends from 50 mm to 150 mm along the x-axis. Its width is 2 µm. The receiver is 0.1 µm below the origin.
The analytical bounds use the minimum and maximum values of (y² + H²)/x² in the view factor integral. Here H is the gap.

### Opposite temperature gradients

Two black squares of 1 m² face each other across a gap of 0.25 m. One temperature increases linearly from 100 K to 300 K. The other decreases from 300 K to 100 K along the same axis.

The net exchange is zero. The two halves of the first square receive +51.60717784 W and −51.60717784 W. The first moment of the heat input is −32.56013463 W m. Independent integration with 48 and 80 points gives the same values.

### Moving aperture

The [strip](../python/radiation_strip.py) is 100 mm long, 20 mm wide and 1 mm thick. The mount at x = 0 connects to a 4 K bath through a joint with h = 10000 W/(m² K). The conductivity is 100 W/(m K).

A black screen at 4 K has a square opening of side 10 mm. The gap H above the strip is 5 mm. The room temperature is 300 K and the strip emissivity is 0.25.

Let ρ be the lateral separation between points on the opening and the strip. For width W and thickness D, the total power P and the first moment M determine the mean tip temperature.

```text
dP = ε σ (300⁴ − 4⁴) H² dA dA′ / [π (H² + ρ²)²]
P  = ∫ dP
M  = ∫ x dP
Mean tip temperature = 4 + P/(h W D) + M/(k W D)
```

The reference uses 4 K for emission from the strip. Between 4 K and 5 K, this approximation changes the mean tip temperature by less than 0.001 mK.

| Aperture center | Reference power | Reference mean tip | holdmydewar, quadrature | holdmydewar, rays |
|---|---:|---:|---:|---:|
| 10 mm | 9.578362 mW | 4.09933239 K | 4.09933236 K | 4.09932172 K |
| 90 mm | 9.578362 mW | 4.47536935 K | 4.47536926 K | 4.47535214 K |

The study covers nine positions at intervals of 10 mm. The ray calculation uses seed 41, 400000 histories per position and eight batches.

| Method | Largest absolute error in mean tip temperature | Acceptance limit |
|---|---:|---:|
| Quadrature | 0.000088 mK | 0.1 mK |
| Rays | 0.128708 mK | 1 mK |

The largest standard error at a vertex or terminal is 0.083968 mK. The specified limit is 0.2 mK.

### Radiating fin

The same strip has a clamp at 300 K. The top face has an emissivity of 0.8 and radiates to an environment at 40 K. The other faces are insulated. The conductivity is 12 (T/300)³ W/(m K).

For base temperature Tᵦ and ambient temperature Tₐ, the potential u = (T⁴ − Tₐ⁴)/(Tᵦ⁴ − Tₐ⁴) satisfies Laplace’s equation. Measure x along the length L from the clamp and z through the thickness H from the insulated face.

```text
β = 4 ε σ Tᵦ³ H / k(Tᵦ)
λₙ tan λₙ = β       for nπ < λₙ < nπ + π/2
aₙ = 4 sin λₙ / (2λₙ + sin 2λₙ)
u = Σ aₙ cos(λₙ z/H) cosh[λₙ (L−x)/H] / cosh(λₙ L/H)
```

The reference uses 128 and 256 modes. The holdmydewar calculation starts with 32 × 1 × 1 subdivisions. The mesh tolerances are 20 mK and 1 µW plus 0.01%. The last two temperature changes are 10.58 mK and 8.22 mK. The final mesh has 63488 tetrahedra.

| Quantity | Series solution | holdmydewar |
|---|---:|---:|
| Lowest exposed temperature | 214.38980 K | 214.38920 K |
| Net outward power | 0.350997882 W | 0.351000127 W |
| Center of heat loss from the clamp | 37.905368 mm | 37.905287 mm |

The largest vertex error is 3.70 mK against a limit of 10 mK. The power error is 6.4 parts per million against a limit of 20. The position error is 0.081 µm against a limit of 0.2 µm.

### Independent temperature field

The [independent calculation](../scripts/check_coupled_fields.py) integrates the aperture and receiver areas separately from holdmydewar. Both calculations use a single mesh with 6 × 2 × 1 subdivisions. This keeps the geometry and mesh identical for the field comparison.

The opening is at 75 mm. The strip has k = 5 W/(m K), h = 400 W/(m² K) and ε = 0.65. The room, screen and sink temperatures are 520 K, 145 K and 70 K. The second case connects the mount to the sink through a strap of conductance 0.006 W/K.

| Mount | Mount temperature | Peak temperature | Maximum temperature difference | Maximum flux difference |
|---|---:|---:|---:|---:|
| Fixed | 70.00000 K | 222.45256 K | 1.624 µK | 1.220 × 10⁻⁵ W/m² |
| With strap | 95.71135 K | 231.90185 K | 1.583 µK | 1.194 × 10⁻⁵ W/m² |

The acceptance limits are 20 µK and 2 × 10⁻⁴ W/m². The strip with the strap absorbs 0.265802 W and emits 0.111534 W.

## Abaqus and NAFEMS T2

The [Abaqus verification case](https://docs.software.vt.edu/abaqusv2025/English/SIMACAEBMKRefMap/simabmk-c-t2.htm) gives a NAFEMS target of 927 K. The [input file](https://docs.software.vt.edu/abaqusv2025/English/SIMAINPRefResources/nt2xx24x.inp) specifies a 0.1 m bar with a 0.01 m square section. The conductivity is 55.6 W/(m K).

One end stays at 1000 K. The other end radiates to 300 K with ε = 0.98. The side faces are insulated. The comparison uses ten initial axial intervals and the published product εσ.

```text
55.6 (1000 − T) / 0.1 = 0.98 × 5.67 × 10⁻⁸ (T⁴ − 300⁴)
```

The scalar solution is 927.00760625 K. holdmydewar gives 927.00760624 K and a heat loss of 4.058377093 W. The largest difference from the analytical temperature profile is 1.53 × 10⁻⁹ K.

## Ansys Mechanical APDL comparisons

### VM107 — Heated thermocouple

The [input listing](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/ans_vm/Hlp_V_VM107TXT.html) uses a one-square-foot area. The comparison retains the published radiation coefficient and temperature offset. In the original units, the scalar balance is

```text
11.85 (1309 − T) = 0.5 × 1.74 × 10⁻⁹ [(T + 460)⁴ − 760⁴]
```

| Quantity | [Published VM107](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/ans_vm/Hlp_V_VM107.html) | holdmydewar |
|---|---:|---:|
| Temperature | 999.95 °F | 999.94998976 °F |
| Heat flow | 3662.24 Btu/h | 3662.242621 Btu/h |

### VM147 — Gray conical enclosure

The [VM147 summary](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/ans_vm/Hlp_V_VM147.html) gives a base emissivity of 0.06. The [input listing](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/ans_vm/Hlp_V_VM147TXT.html) specifies **0.6**. The holdmydewar comparison uses the input listing.

The base and top radii are 75 mm and 50 mm. The height is 75 mm. The base receives 6000 W/m². The wall has an emissivity of 0.8 and zero net heat flow. The top stays at 550 K with an emissivity of 0.5.

| Reference or method | Base temperature |
|---|---:|
| Published target | 904 K |
| Published Ansys result | 907 K |
| holdmydewar, 50 sectors and 32768 histories per surface | 906.755 K |
| Three uniform zones, base emissivity 0.6 | 906.054 K |
| Three uniform zones, base emissivity 0.06 | 1226.257 K |

The standard error of the holdmydewar result is 0.155 K. The last two rows show how the base emissivity affects the temperature.

### VM230 — Two conducting spherical shells

The [VM230 case](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/ans_vm/Hlp_V_VM230.html) combines conduction and diffuse gray radiation. The [input listing](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/ans_vm/Hlp_V_VM230TXT.html) uses calculated interface temperatures to obtain comparison fluxes. The independent reference solves the conduction and radiation equations together.

| Property | Inner shell | Outer shell |
|---|---:|---:|
| Radius interval | 0.5–1 m | 2–2.5 m |
| Conductivity | 1 W/(m K) | 1 W/(m K) |
| Fixed boundary temperature | 100 K | 1000 K |
| Emissivity at the gap | 0.5 | 0.4 |

Let q be the inward heat flux magnitude at a radius of 1 m. In SI units, the equations are

```text
T₁ = 100 + q
T₂ = 1000 − 0.1 q
q = σ (T₂⁴ − T₁⁴) / [1/0.5 + (1/2)² (1/0.4 − 1)]
```

The solution gives 808.09588046 W/m² at the inner interface and 202.02397012 W/m² at the outer interface. The temperatures are 908.09588046 K and 919.19041195 K. Total power is 10154.83233 W. With the published rounded σ of 5.67 × 10⁻⁸ W/(m² K⁴), the inner flux is 808.09521287 W/m².

#### Isothermal interfaces

| View factor | Exact | Published Ansys | holdmydewar |
|---|---:|---:|---:|
| Inner to outer | 1 | 0.999 | 1.000000 |
| Outer to inner | 0.25 | 0.247 | 0.249893 |
| Outer to outer | 0.75 | 0.753 | 0.750107 |

For gray surfaces with exact radial conduction, holdmydewar gives 808.06726 W/m² with 65536 histories per surface. This result meets the convergence criteria. The difference from the analytical value is 0.0035% of the inner flux.

#### Local interface temperatures

The next calculation gives each vertex its own temperature. Each row uses a new mesh for both thermal and optical surfaces. The parameter n specifies the number of divisions along each cube edge before projection onto the sphere. The parameter r gives the number of radial intervals per shell.

**All five runs return `max_levels`.** Each run uses one mesh to measure the effect of a change in geometry. These results show the trend in area means. They cannot establish convergence at each vertex.

| n / r | Histories per side | Mean inner flux | Mean outer flux | Inner flux error | Total power |
|---|---:|---:|---:|---:|---:|
| 3 / 3 | 16384 | 866.691 W/m² | 216.673 W/m² | +7.251% | 10276.82 W |
| 5 / 5 | 32768 | 828.509 W/m² | 207.127 W/m² | +2.526% | 10194.47 W |
| 8 / 8 | 65536 | 815.940 W/m² | 203.985 W/m² | +0.971% | 10169.26 W |
| 12 / 10 | 131072 | 811.962 W/m² | 202.991 W/m² | +0.478% | 10166.09 W |
| 16 / 14 | 131072 | 810.168 W/m² | 202.542 W/m² | +0.256% | 10159.89 W |

The finest mesh has 258048 tetrahedra. The mean interface temperatures are 907.960 K and 919.143 K. The maximum temperature standard error is 1.57 K. The largest absolute bias estimates are 0.164 K and 0.624 W. All five runs meet the sampling limits of 2 K and 3 W.

The [Ansys result table](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/ans_vm/Hlp_V_VM230.html) gives **nodal** fluxes of 777.465 and 201.014 W/m². The corresponding targets are 810.324 and 202.581 W/m². Compare the area means above with the analytical shell solution. Use the same node locations for a nodal comparison.

## Reflections and uncertainty

Two reflective shells have emissivities of 0.03 and 0.04. The analytical effective area divided by the inner area is 0.02542373.
The calculation uses n = 4, seed 173, 2048 histories per side and a limit of 1024 interactions per path.
Both settings of `compact_reflections` give 0.02539961 with a standard error of 0.00003418.
The maximum temperature standard error is 0.231 K. The limit is 0.25 K.

For a nonlinear thermal calculation, a small sample can also cause bias. The next comparison holds the VM230 mesh at n = 4 and r = 3. It uses seeds 801 to 812 and eight batches per run. All flux values refer to the inner surface in W/m².

| Histories per side | `compact_reflections` | Mean flux | Standard deviation across seeds | Mean estimated bias |
|---:|---|---:|---:|---:|
| 4096 | `true` | 845.50298 | 0.06645 | −0.16214 |
| 4096 | `false` | 845.51254 | 0.06565 | −0.15390 |
| 16384 | `true` | 845.61113 | 0.02640 | −0.04002 |
| 16384 | `false` | 845.61336 | 0.02625 | −0.03807 |

For seed 801 at 4096 histories per side, the maximum heat standard error is 0.460 W. The largest absolute bias estimate is 2.010 W. The bias estimate is above the 1.25 W tolerance. The calculation stops at `max_rays`. Examine these two values before you accept a [ray calculation](coupled.md#convergence-criteria).

## Performance

The [benchmark](../scripts/benchmark_coupled.py) ran twice on an Apple M1 Pro with a Rust 1.90.0 release build and six worker threads. The ray calculations used Embree. Each series includes one warm-up run and five timed runs. The tables give the range of the two medians for time and peak resident memory.

The time includes startup, JSON transfer, the thermal solution and uncertainty checks. For iteration counts, calculation times and ray statistics, add `--details`.

### Strip with the opening at 90 mm

All four cases start with 40 × 2 × 1 subdivisions. One uniform refinement gives 3840 tetrahedra. The temperature tolerance is 1 mK. The uniform patches use heat loads from a separate integration before the timed run. The local models calculate the illumination during the timed run.

| Method | Time | Peak memory | Mean tip error |
|---|---:|---:|---:|
| One uniform patch | 16.8–18.0 ms | 4.8–4.9 MiB | −188.019 mK |
| 40 uniform patches | 54.5–55.1 ms | 6.0–6.1 MiB | −0.028864 mK |
| Local quadrature | 40.4–41.5 ms | 10.0–10.1 MiB | −0.000065 mK |
| Local radiation, 524288 histories | 376.2 ms | 67.9–68.6 MiB | +0.088653 mK |

The single patch meets the mesh tolerance for a uniform heat load. Its mean tip temperature differs from the aperture solution by 188 mK. Mesh refinement cannot correct the assumed distribution of heat.

### Reflective shells

The shell case uses 12960 tetrahedra and 16384 histories per side in four batches. Both settings give `max_rays`. The table compares the time and memory for this fixed ray count.

| `compact_reflections` | Time | Peak memory | Mean inner flux |
|---|---:|---:|---:|
| `false` | 2.4073–2.4429 s | 576.5–584.5 MiB | 823.4739 W/m² |
| `true` | 0.3910–0.4012 s | 200.8–205.4 MiB | 823.4702 W/m² |
