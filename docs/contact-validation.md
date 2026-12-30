# Thermal contact verification

These checks compare [thermal contacts](contacts.md) with analytical solutions, independent finite element results and published benchmarks. The reported Ansys and Abaqus references come from their verification manuals. The commands run holdmydewar and independent reference calculations.

## Run the checks

Use the [development environment](validation.md#set-up-the-development-environment). Run these commands from the repository root.

```sh
cargo test --locked --test contacts
uv run --locked python -m unittest discover -s python -p test_contacts.py
RAYON_NUM_THREADS=6 uv run --locked python scripts/check_contacts.py --full
RAYON_NUM_THREADS=6 uv run --locked python scripts/check_contact_fields.py
RAYON_NUM_THREADS=6 uv run --locked python scripts/check_stepped_shell.py --full
```

The last two commands use `uv` for the other numerical libraries.

## Slabs and a cold strip

The [slab tests](../tests/contacts.rs) start with a 4 K bath and a heater power of 0.4 W. The solid resistance is 10 K/W and the joint resistance is 5 K/W. The reference temperatures are 6 K at the joint and 10 K at the heater. The tests compare the temperature at each vertex with the analytical solution.

For a nonlinear slab with k = 2T and h = 40T, the solution is T² = 36 + 400x in SI units. Other tests change the contact coefficient, reverse the heat flow and use different triangulations on the two faces.

### Reverse heat flow at a corner

The [triangular joint test](../tests/contacts.rs) uses a face of 0.5 m² and a bath at 5 K.
The face temperature increases linearly from 4 K at one corner to 14 K at the opposite edge.
The contact coefficient increases in proportion to temperature and equals 1 W/(m² K) at 1 K.

Let s be the fraction of the distance from the corner to the opposite edge.
The heat flux in W/m² is [(4 + 10s)² − 25]/2.
Positive heat flows into the bath.
Integration with the area element s ds gives 7.91667 mW of reverse heat flow for s < 0.1.
The net heat flow is 23.58333 W.
The test compares the unrounded values within 10⁻¹² W and the flux limits of −4.5 and 85.5 W/m² within 10⁻¹² W/m².

The [strip](../scripts/check_contacts.py) is 20 mm wide and 1 mm thick. The isothermal heater at x = 0 supplies 10 mW. The underside transfers heat to a 4 K bath. The other faces are insulated. The conductivity is 100 W/(m K) and the contact coefficient is 100 W/(m² K).

| Contact length | Analytical heater temperature | holdmydewar | Difference |
|---|---:|---:|---:|
| 50 mm | 4.17212713 K | 4.17211545 K | −0.0117 mK |
| 100 mm | 4.15870816 K | 4.15867481 K | −0.0334 mK |
| 100 mm, finer initial mesh | 4.15870816 K | 4.15870620 K | −0.0020 mK |

An increase in contact length from 50 mm to 100 mm decreases the heater temperature by 13.441 mK. The analytical decrease is 13.419 mK. The finer initial mesh has 80 × 8 × 2 subdivisions.

### Effect of a uniform heat flux

The [comparison model](../python/test_contacts.py) removes the same 10 mW uniformly across the underside. The heater temperature is 4.183351 K for the 50 mm strip and 4.216676 K for the 100 mm strip.

With uniform heat flux, the longer strip has a warmer heater. Its coldest vertex is at 3.967 K, below the bath temperature. The uniform load continues to remove heat there. A local contact reverses the heat flow when the surface temperature falls below the bath temperature.

### Independent strip solution

Let D, W and L be the thickness, width and length. Measure z from the contact into the strip. The temperature rise θ = T − T_bath satisfies Laplace’s equation with k ∂θ/∂z = hθ at z = 0.

For each positive root a of a tan(a) = hD/k, the series uses these coefficients and power relation.

```text
c(a) = [sin(a)/a] / [1/2 + sin(2a)/(4a)]
θ/θ_heater = Σ c(a) cos[a(1 − z/D)] cosh[a(L − x)/D] / cosh(aL/D)
P/θ_heater = k W Σ a tanh(a L/D) c(a) sin(a)/a
```

The check increases the number of modes from 512 to 1024. The heater and far corner temperatures must each change by less than 10⁻¹⁰ K.

For two identical strips with opposite loads, symmetry gives twice the contact coefficient in the half model. At h = 50 W/(m² K), the exact hot end is 4.31741633 K. Matching meshes give 4.31734963 K. Different face subdivisions give 4.31739595 K.

For conductivity and contact conductance proportional to (T/T₀)ᵖ, the series applies to U = T₀[(T/T₀)ᵖ⁺¹ − 1]/(p + 1). The reference temperature T₀ is 4 K. The heater errors are below 0.032 mK for p = 1, 1.5, 2 and 3. The largest heater error across all 17 strip cases is less than 0.067 mK.

### A joint with zero net heat

The ends of a 100 mm strip stay at 4.1 K and 3.9 K. A 4 K bath contacts the underside. Symmetry gives 4 K at the midpoint and equal heat flows in opposite directions.

| Quantity | Analytical | holdmydewar |
|---|---:|---:|
| Forward power | 4.165033 mW | 4.166470 mW |
| Reverse power | 4.165033 mW | 4.166470 mW |
| Absolute net power | 0 W | Less than 10⁻¹² W |

The reference replaces the cosh ratio with sinh[a(L/2 − x)/D] / sinh[aL/(2D)] on the warm half. Its integral from the heater to the midpoint is (D/a) tanh[aL/(4D)].

## Independent finite element calculation

The [field check](../scripts/check_contact_fields.py) compares 24 pairs of distorted solids with different planar triangulations. Each calculation uses the same initial meshes. The independent reference uses scikit-fem for the solids and Shapely for the overlap of the faces.

| Largest absolute difference | 12 constant cases | 12 nonlinear cases | Limit |
|---|---:|---:|---:|
| Vertex temperature | 6.51 × 10⁻¹¹ K | 5.79 × 10⁻¹⁰ K | 10⁻⁷ K |
| Contact power | 1.23 × 10⁻¹¹ W | 4.61 × 10⁻¹¹ W | 10⁻⁸ W |
| Sink power | 3.39 × 10⁻¹⁵ W | 2.65 × 10⁻¹¹ W | 10⁻⁸ W |

This comparison checks the equations on one mesh. The expected status is `converged = false` because there is no second mesh for a spatial comparison.

## Published benchmarks

### LS-DYNA 008 — Two beams and a joint

Each beam has a length of 1.5 m, a square section of 0.2 m × 0.2 m and a conductivity of 46 W/(m K). The end temperatures are 1 °C and 4 °C. The joint conductance of 1.84 W/K gives h = 46 W/(m² K). [Ansys VM-LSDYNA-SOLVE-008](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/lsdyna_vm/vm-lsdyna-solve-008.html)

The series resistances give 1.38 W and 2.125 °C on the cold side of the joint. holdmydewar agrees within 2 × 10⁻⁹ W and 2 × 10⁻⁹ K. The published LS-DYNA result is 2.122 °C.

### Abaqus gap conductance

The [Abaqus verification case](https://abaqus.uclouvain.be/English/SIMACAEVERRefMap/simaver-c-gapconductance.htm) specifies two unit cubes with a conductivity of 150 W/(m K). The temperature difference across both cubes and the gap is 1000 K. The [DC3D8 input](https://abaqus.uclouvain.be/English/SIMAINPRefResources/mgcood1hts.inp) gives four values of h.

The reference power is Q = 1000/(2/150 + 1/h) in SI units. The manual gives the input conditions without a separate numerical result table.

| h in W/(m² K) | Analytical power | holdmydewar |
|---:|---:|---:|
| 15 | 12500 W | 12500 W |
| 150 | 50000 W | 50000 W |
| 300 | 60000 W | 60000 W |
| 3000 | 73170.7317 W | 73170.7317 W |

### Ansys VM162 — Circular fin

The [VM162 model](https://ansyshelp.ansys.com/public/Views/Secured/corp/v251/en/ans_vm/Hlp_V_VM162.html) has a hot base on a 5° fin sector. Both broad faces and the rim transfer heat to an isothermal environment. The convection boundary has the same flux law as a contact with a bath.

The comparison uses the dimensions in the [input listing](https://ansyshelp.ansys.com/public/Views/Secured/corp/v251/en/ans_vm/Hlp_V_VM162TXT.html). It evaluates the original corner at node 29 and multiplies the sector heat by 72. The table retains the source units.

| Quantity | Published Ansys | holdmydewar | Absolute difference |
|---|---:|---:|---:|
| Outer corner temperature | 52.37 °F | 52.36708 °F | 0.00292 °F |
| Complete fin heat flow | 101.70 Btu/h | 101.66146 Btu/h | 0.03854 Btu/h |

The field tolerance is 0.1 K and the relative power tolerance is 0.2%. A decrease from four to two angular chords changes the temperature by 0.00287 °F and the power by 0.01543 Btu/h.

### LS-DYNA 012 — Stepped shell

The [published model](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/lsdyna_vm/vm-lsdyna-solve-012.html) has three cylindrical parts with two joints. Their radial intervals are 1–2 m, 2–3 m and 3–4 m. Their lengths are 2 m, 3 m and 3 m. The conductivity is 1 W/(m K).

The bore stays at 0 °C. The inward flux at the outer wall is 20 W/m². The extra meter at the first joint is insulated. The step causes axial heat flow near the end of the joint.

The summary gives a conductance of 1000 W/K for each joint. The [input file](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/lsdyna_vm/lsdyna_vm_input_files.html) sets H0 to 1000. The [independent calculation](../scripts/check_stepped_shell.py) tests both interpretations on the original eight-element mesh.

- A coefficient of 1000 W/(m² K) gives 143.495 °C.
- A total conductance of 1000 W/K per joint gives 146.521 °C.

The comparison uses the coefficient per unit area. This value gives the published temperature of 143.5 °C at the stated precision.

| Method | Mean at four outer stations |
|---|---:|
| Published LS-DYNA | 143.5 °C |
| Independent axisymmetric model, 8 elements | 143.495 °C |
| holdmydewar, coarse 3D wedge, `max_levels` | 142.259 °C |
| Independent axisymmetric model, 32768 elements | 150.499 °C |
| holdmydewar, refined 1° wedge, 442368 tetrahedra | 150.502 °C |
| Independent cosine and Bessel expansion | 150.510 °C |

Refinement changes the four-station mean by approximately 7 K in the axisymmetric model. The refined holdmydewar result agrees with the expansion within 0.009 °C. The reference area mean is a different quantity, 150.462 °C.

The 3D calculation uses a 1 K field tolerance and a 1% power tolerance. The last maximum change is 0.159 K. A reduction of the wedge angle to 0.5° changes the four-station mean by less than 0.0002 °C. The 0.015 °C comparison limit applies to the four stations and the area mean.
