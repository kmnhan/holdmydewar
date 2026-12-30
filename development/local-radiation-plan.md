# Local radiation on thermal meshes

**Original design** · Baseline `a5fa3f9`

The solver is implemented. See the [current interface and assumptions](../docs/coupled.md) and [verification results](../docs/coupled-validation.md). The text below records the plan. The opposing-gradient reference moment has been corrected by integrating both halves independently.

Two implementation decisions refine the plan. A larger ray budget starts an independent production estimate and restarts the mesh comparisons. A prepared study caches its pilot and latest complete estimate for sweeps. Repeated absorptions can use weighted return sampling to limit storage. The solver checks the estimated nonlinear sampling bias alongside standard errors.

The first objective is to predict how moving an aperture changes a cold part's temperature, even when its total load stays the same.

**Keep the location of every exchange.** Trace the optical scene once for each independent batch. At each thermal iteration, interpolate temperature at the two ends of each path, compute the heat exchanged and distribute it to the same vertices. This gives the existing sparse contact solver a radiation term. Only physical terminals such as the cold head, shield mount and room enter the dense network.

The first deliverable is one nonisothermal solid facing prescribed black surroundings through an aperture. It needs local absorption, local emission and a finite joint to the cold head. Generalize to reflected paths between finite bodies after this passes. The initial scope is steady conduction with fixed geometry and opaque, gray, reciprocal finishes with diffuse or specular reflection.

## Why this design

The original [exchange](../src/rays/exchange.rs) combines rays by isothermal network node. [Surface patches](../src/mesh/patch.rs) then distribute a prescribed total uniformly. Refining the tetrahedra preserves that assumed distribution. Hand-splitting the receiver works, but [condensation](../src/mesh.rs) requires a unit solve for every independent terminal and [patch reduction](../src/mesh/patch.rs) forms a dense response. One terminal per triangle would put the most numerous unknowns in the most expensive part of the solver.

A synthetic strip illustrates the consequence. These are **existing** holdmydewar results using deterministic integrated illumination and either one patch or forty equal strips along the length. Both versions passed the 1 mK mesh test starting with 40 × 2 × 1 bricks split into tetrahedra. The [reference calculation](#the-moving-aperture-test) uses the first spatial moment of the heating.

| Opening center from mount | Heat to mount | One patch, mean tip | 40 patches, mean tip | Independent mean tip |
|---|---:|---:|---:|---:|
| 10 mm | 9.5784 mW | 4.28735 K | 4.09936 K | 4.09933 K |
| 90 mm | 9.5784 mW | 4.28735 K | 4.47534 K | 4.47537 K |

The new solver should recover the **0.37604 K change** with one named surface. The example isolates the loading error. A second test must vary emission appreciably because self-emission is tiny near 4 K in this example.

## The physical calculation

Use linear temperature interpolation on radiating faces, consistent with [contact integration](../src/mesh/contact/interface.rs). An endpoint on a triangle has three shape weights, its barycentric coordinates. A terminal has one weight of one. Extend both vectors by zeros into the common thermal degrees of freedom and sum entries sharing a clamp.

For one exchange sample of effective area `B ≥ 0` in m², define

```text
a = Nₐᵀ T                  b = Nᵦᵀ T                  d = Nₐ − Nᵦ
g = σ B (a + b)(a² + b²)                               W/K
Q = g (a − b) = σ B (a⁴ − b⁴)                         W, positive from a to b
R += d Q                                               outgoing heat residual
K += g d dᵀ                                            frozen operator
```

Evaluate the two temperatures **before** taking fourth powers. A fourth power of the face mean and a mean of nodal fourth powers both give the wrong result for a temperature gradient. Use a difference form for interpolation and for `a − b` so a constant field gives exactly zero net heat.

Three useful properties follow.

- Both endpoint weights sum to one. The source loses exactly the heat received at the other end. Linear weights also preserve the first moment of the deposited load within a triangle.
- Each frozen contribution is symmetric positive semidefinite. It fits the current conjugate gradient solver. In the existing signed-edge representation add `−g dᵢ dⱼ` once for each distinct pair `i < j`, at most 15 edges. Merge repeated degrees of freedom first. Individual edge signs may differ.
- At the temperature used to form it, `K T` equals the nonlinear residual. This is a secant approximation for the next iterate. The exact Newton derivative is generally nonsymmetric. Keep it out of the conjugate gradient solve.

A path returning to the same mesh can exchange heat between different locations. Discard only an identically zero temperature difference for all states, such as coincident thermal weights. Retain equal-temperature pairs whose temperatures can later separate.

## Implementation sequence

Keep three data lifetimes explicit in Rust. Each row consumes the result of the preceding row.

| Lifetime | Owns | Rebuild when |
|---|---|---|
| Optical scene and sample batches | Visibility tree, guides and weighted pairs of physical points | Geometry, finish or sampling changes |
| Thermal mesh level | Endpoint interpolation weights, degree-of-freedom indices and sparse coefficient locations | Mesh, constraints or sample set changes |
| Nonlinear iteration | Endpoint temperatures, heat flows and frozen conductances | The temperature estimate changes |

Steps 1–3 establish the first end-to-end case. Step 4 adds finite bodies. Apply steps 5–6 to both cases before exposing the [public interface](#proposed-user-interface).

### 1. Prove the local law before tracing rays

Introduce a small internal exchange record with two endpoints and an area. Feed it deterministic points and weights in Rust tests. Extract the signed shape-function assembly from [the contact interface](../src/mesh/contact/interface.rs) so both laws share the small matrix scatter and retain separate physics and diagnostics.

Start with one triangle facing a black environment. Reuse the contact module's seven-point, degree-five triangle rule. It integrates the nodal load exactly for linear temperature and constant emissivity. Use the [analytical triangle and equilibrium tests](#independent-verification-before-release). Check the frozen matrix against an independently evaluated nonlinear residual, including shared vertices, reversed orientation, a common clamp and zero kelvin.

**Exit condition.** No optical dependency is needed to verify energy, the load centroid or the fourth-power law.

### 2. Preserve optical endpoints through the existing tracer

Create an internal transport callback for an absorption event. The existing node tally and the new spatial tally consume the same paths. Specialize the hot loop at compile time so ordinary `trace` and `exchange` need no per-event allocations.

| Code | Required change |
|---|---|
| [Mesh boundaries](../src/mesh/patch.rs) | Reuse exterior-face validation and outward winding. Return oriented vertex IDs alongside coordinates. Keep a stable root face ID assigned before any sorting. |
| [Ray mesh](../src/rays/mesh.rs), [geometry](../src/rays/geometry.rs), [BVH](../src/rays/bvh.rs) | Carry original ID, side, and the intersection's existing `u,v` through both traversal paths. Use `(1−u−v,u,v)` in the oriented order. Tree storage indices can change. |
| [Position sampler](../src/rays/aperture/position.rs) | Return coordinates for both the ordinary and targeted launch. Each has its own origin within the same primary history. |
| [Transport](../src/rays/transport.rs) | Emit the original launch endpoint, actual absorption endpoint and deposited weight before aggregation. Preserve the launch point across specular bounces and sampled diffuse continuations. |
| [World and sampling](../src/rays/mod.rs) | Separate geometry and fixed optical coefficients from temperature-dependent diagnostics. Tallying exchange areas must require no guessed temperature on a mesh. |

For the first scene, launch only from the finite radiating mesh. A hit on a prescribed black mask or escape to the black environment gives a one-sided estimate with `B = A ε p / n` for launch area A, emissivity ε, deposited weight p and n histories. Reciprocity supplies heating from these surroundings. Include the equal and opposite terminal reaction. Exclude exchange between the prescribed surroundings themselves from this boundary model and state that scope in the output.

**Exit condition.** Summing spatial tallies by endpoint gives the legacy one-sided estimate for identical launches. Rotating, reindexing or reordering a mesh preserves physical locations. Existing guided pinhole, mirror, blocked aperture and complementary sampling checks pass unchanged.

### 3. Couple to the solid and network

Generalize [contact assembly](../src/mesh/contact/assembly.rs) into a shared internal assembly driver. Keep the public contact entry point and current defaults. Consume a radiation patch as geometry, just like a contact footprint. Give its vertices their original degrees of freedom. A reservoir temperature comes from the corresponding network node.

1. Build the mesh operator and bind exchange endpoints to its current degrees of freedom. Keep radiative terminals distinct from material vertices so a 300 K room cannot expand a cold material's fit range.
2. Mark assemblies with radiation as nonlinear even with constant conductivity and contact conductance. Add the radiation contribution to `System::freeze`. Reuse condensation, the existing network solve including cooler maps, field recovery and bounded Aitken iteration. Seed cold solids from their prior field or physical mount. Initialize known radiative terminals at their actual temperatures.
3. Reevaluate conduction, contact and radiative heat at the candidate temperatures. Check free equations, terminal reactions, network residuals and temperature updates. Do not count radiative reactions again as network links. Reject out-of-domain solutions and diagnose stagnation or a disconnected component. A zero–zero pair carries no power. Handle a vanishing trial slope without silently adding a physical heat path.
4. Allow radiation without a contact in the shared driver and refinement marking. Count radiative terminals when checking solvability. The existing condensation requires two distinct external terminals. Handle the trivial unloaded one-bath equilibrium directly. Diagnose unanchored components, terminals with no sampled connection and unsupported layouts before condensation.

**Exit condition.** Recover the moving aperture's temperature change with a single named receiver on prescribed meshes, first with deterministic samples and then with guided rays. A two-stage cooler case balances at both stages with the same optical samples throughout the nonlinear solve.

### 4. Add reciprocal exchange between bodies

Use one launch population per emitting surface side of uniform finish, independent of how many thermal triangles it covers. For a deposit of weight `p` from side i into side j, use

```text
cᵢ = Aᵢ εᵢ / nᵢ                nᵢ independent primary histories
B  = ωᵢⱼ cᵢ p
```

The tracer already includes spatial and directional sampling weights, reflection losses and the absorbing finish's emissivity in `p`. Apply the emitter's emissivity once through `cᵢ`. The pair law already includes emission in both directions.

| Case | Weight ωᵢⱼ | Reason |
|---|---:|---|
| Prescribed black boundary or escape in step 2 | 1 | Only the finite side launches |
| Two distinct launching sides | cⱼ / (cᵢ + cⱼ) | Opposite estimates of the same reciprocal exchange add with weights summing to one |
| Return to the same launching side | ½ | The integral over ordered point pairs samples both orientations |

Choose weights before observing deposits. Never double a rare path because its reverse had zero hits. Perfect reflectors remain obstacles with no thermal launches. Keep directional tallies before combining them. Check launched weight against absorption, escape and truncation for each side, and compare forward and reverse areas with their uncertainties. Exact pairwise energy balance alone cannot reveal a missing path or a factor of two.

Extend `groups` to join assemblies coupled by radiation between free fields. Shared isothermal nodes stay network terminals. Emit purely node-to-node exchange once through `Law::EffectiveRadiation`. Partition contributions by their endpoint types so each path enters exactly one calculation. Preserve self-view through concavities and mirrors.

**Exit condition.** Isothermal limits agree with [diffuse enclosure exchange areas](../src/radiation.rs) and legacy ray estimates within sampling and truncation errors. Run the opposing-gradient test below twice, with the two squares sampled separately and as a single launch population. Both must give the same nonzero local loads. This tests the self-return factor of ½. Also test a partly absorbing mirror with multiple deposits.

### 5. Refine the thermal field and the ray estimate separately

Keep optical triangles in world coordinates. Extend [edge bisection](../src/mesh/contact/refine.rs) to record boundary parent and child IDs. Locate **both** endpoints in the children using root barycentric coordinates, with a deterministic tie break on an edge. Preserve the same points, weights and aperture guides. Interpolate coarse temperatures linearly on radiating faces as on contacts, and in conductivity potential in the interior.

At each level, apply three separate checks.

1. **Equation balance.** Solve the original nonlinear balances to tighter tolerances than the requested changes in temperature and watts. Report free-field, terminal and network residuals independently.
2. **Spatial resolution.** Use the same histories on adjacent meshes. Alongside contact refinement, mark illuminated regions by the residual at candidate new vertices after interpolating the coarse solution. Compare temperatures at old and new vertices, terminal powers and local heat redistribution on a common subdivision. Track incoming and outgoing heat separately. Retain two consecutive passing comparisons and a final uniform refinement. Total watts and load centroid can agree even on a poor mesh.
3. **Sampling resolution.** Track positive primary histories and weight concentration by surface region and source. Increase samples before refining a poorly sampled hot spot. Otherwise a few fixed deposits become artificial point heaters. When the sample set changes, recompute both levels and restart the pass count. Retain an ordinary sampling component when targeting small openings.

Use pilot batches to choose refinement, guides and counts. Lock them, then collect independent, equal-size validation batches and solve with their pooled weights. Keep every split and bounce of a primary history together. Estimate uncertainty in **temperatures and stage loads** by leaving out one batch at a time, renormalizing and re-solving on the final mesh. Use the jackknife standard error and flag any replicate that fails to solve. Also check the final mesh comparison on common validation histories.

Apply [unseen-term limits](aperture-sampling.md#unobserved-contributions) to predeclared spatial regions and sources, using an explicit temperature envelope. Recheck discarded path weight against that envelope. Zero sample variance cannot certify an unseen opening. Keep sampling uncertainty, possible unseen heat and truncation separate. Avoid claiming joint confidence after adaptive selection.

Only report `converged` when all checks pass their own budgets. Identify the limiting quantity, location and remedy. Exhausted sample, bounce, cell, level or memory budgets must return an incomplete result. Preserve [contact failure semantics](../docs/contacts.md) for invalid inputs and failed solves. Midpoint subdivision cannot correct a coarse curved optical surface. Repeat the optical geometry study separately.

### 6. Keep optical work out of the thermal iteration

Start with a transparent list of deposits as the reference implementation. Store side and root face IDs, two independent barycentric coordinates per mesh endpoint, unnormalized weight and batch membership. Use fixed, independently seeded history blocks and deterministic Rayon reductions. Appending blocks must preserve old paths and update all sample normalizations.

- Compile the scatter pattern once per mesh and sample set. At each freeze, update coefficients in place, coalesce repeated edges and reuse them for every right-hand side. With E deposits, Z distinct radiation edges and P external terminals, target O(E + Z) extra work per freeze, O(Z) per conjugate gradient step and P − 1 unit solves per condensation, plus field recovery. Record P because merging assemblies can increase it. Bound memory before allocating. Reflections can make E far larger than the launch count.
- If profiling warrants it, compress heavily sampled face-to-terminal pairs into the 21 degree-five barycentric moments `Σ B λ₁ⁱ λ₂ʲ λ₃ᵏ` with `i+j+k=5`. The frozen conductance is cubic and the shape product quadratic. Lower moments follow from `Σ λ = 1`. This is exact for the sampled operator at one mesh level. Store moments by validation batch so omitting a batch takes a subtraction and rescaling. Keep raw samples or replay them deterministically for refinement and spatial diagnostics. Verify against direct scatter before enabling.
- Reuse optical samples across temperature, material and cooler sweeps. Invalidate them on changes to geometry, placement, winding, masking, finish, sampling or path settings. Rebind only the thermal mapping for nested refinement and clamp changes. Temperature-dependent optics, moving surfaces and spectral transport need separate models.

**Performance gates.** Require zero ray launches inside a fixed-sample thermal solve and no dense face-pair allocation. Benchmark the aperture case against forty terminals at matched accuracy. Record trace, remapping, assembly, linear solve, total time, peak memory and iteration counts. Include a million-deposit stress case and a low-emissivity cavity. Target less than 10% median regression on existing [release benchmarks](../examples/benchmark.rs) and [aperture checks](../scripts/check_apertures.py) on the same hardware and thread count. These are proposed targets.

## Proposed user interface

Add `coupled::Study`, `holdmydewar coupled` and `hmd.coupled(study, require_converged=True)`. Reuse the [contact study](../docs/contacts.md) inputs and add a `radiation` section. Leave existing Rust struct literals, JSON and commands compatible. This proposed fragment shows the first case in metres, with the strip's top at z = 0. The ray count is an initial pilot budget.

```json
{
  "radiation": {
    "environment": {"node": "room"},
    "reservoirs": [{
      "node": "mask",
      "geometry": {
        "kind": "panel", "center_m": [0.01, 0.01, 0.005],
        "normal": [0, 0, -1], "x_axis": [1, 0, 0],
        "holes": [{"shape": {"kind": "rectangle", "width_m": 0.01, "height_m": 0.01}}]
      }
    }],
    "surfaces": [
      {"mesh": "strip", "patch": "exposed", "emissivity": 0.25, "specular": 0.0}
    ],
    "sampling": {"rays": 100000, "seed": 41}
  }
}
```

- Read temperatures only from the mesh field and `network.nodes`. Prescribed black reservoirs require fixed temperatures. Use each selected exterior face once, facing outward. Reject volume patches, repeated facets and overlaps with contact footprints. Report unexpected back-face hits as geometry errors. Require explicit optical coverage of obstructions. List omitted boundaries and warn against duplicate manual radiation links or enclosures.
- Report per-surface incoming and outgoing exchange powers, net watts **positive into the solid**, terminal reactions, heat centroids for each direction, sampling uncertainty and convergence history. Distinguish sampled gross powers from analytical emitted power. Export final triangle averages in W/m² on the boundary mesh alongside vertex temperatures. Include a per-body and whole-system energy balance.

## The moving aperture test

Use a synthetic strip of length L = 100 mm, width W = 20 mm and thickness D = 1 mm, with k = 100 W/(m K). The whole x = 0 end contacts a 4 K bath with h = 10,000 W/(m² K). Insulate all other faces except the gray top with ε = 0.25. An infinite black 4 K screen sits H = 5 mm above it. Place a 10 mm square hole on the width centerline and move its center from x = 10 to 90 mm in 10 mm steps. The background is black at 300 K.

Integrate the parallel-plane kernel independently by deterministic quadrature. Let ρ be the lateral distance between surface and opening points.

```text
dB = ε H² dA_surface dA_hole / [π (H² + ρ²)²]
dP = σ (300⁴ − 4⁴) dB
P = ∫ dP                 M = ∫ x dP
mean tip temperature = 4 + P/(h W D) + M/(k W D)
```

The last line follows by integrating the axial heat balance over each cross section. It is exact for the actual signed net surface heating. The expression for dP neglects excess cold emission. Verify the top stays between 4 and 5 K, which bounds this omission by εσ(5⁴ − 4⁴)LW, or less than 0.001 mK at the tip.

At the two extreme positions expect 9.57836221 mW and centroids 10.740996 and 89.259004 mm. The area-mean tip temperatures are **4.09933239 and 4.47536935 K**. Require errors below 0.1 mK with deterministic integration and below 1 mK with guided rays across the sweep. Check total heat, centroid, local redistribution and the change in tip temperature. For this benchmark, target a tip standard error below 0.2 mK across at least eight independent equal-size batches. Force insufficient rays and premature truncation in negative tests that must withhold convergence.

**Why adapt the ray count?** On the existing rectangular `trace` probe with seeds 41–48 and 100,000 histories each, the mean reported power standard error was about 60 µW at either extreme. Holding the centroid fixed, this translates to about 0.63 mK near the mount and 3.0 mK near the tip. The coupled calculation must also account for centroid motion and its correlation with power. Measure the uncertainty of the solved temperature directly.

## Independent verification before release

- **Strong temperature gradient.** For a black 1 m² triangle at vertex temperatures 100, 200 and 300 K facing a 0 K bath, the exact power is `σ Σ T₁ⁱ T₂ʲ T₃ᵏ / 15` over nonnegative exponents summing to four. Require **113.78551334 W** and outgoing nodal powers 22.84350837, 34.83230000 and 56.10970497 W. Using the mean temperature gives 90.72599070 W. Averaging nodal fourth powers gives 185.23223102 W.
- **Opposing gradients.** Place two aligned, parallel black unit squares 0.25 m apart. Prescribe `T₁(x) = 100 + 200x` and `T₂(x) = 300 − 200x` for x from 0 to 1 m along the same world axis. Isolate their mutual exchange. Both mean temperatures are 200 K and the net exchange is zero. Yet the first square's left half gains **51.60717784 W** and its right half loses the same amount. Integrate the parallel-plane kernel above with ε = 1 and the two local fourth powers. Tally each half by hit location. The first moment of heat into square 1 is **−32.56013463 W m**. Integrate both halves independently. The fourth powers make the local distribution asymmetric even when the two halves have equal and opposite total heat. Check the moment directly from the nodal loads.
- **Floating equilibrium.** A single isothermal plate between two prescribed boundaries must reach `T⁴ = (B₁ T₁⁴ + B₂ T₂⁴)/(B₁ + B₂)` from hot and cold starts. Include a uniform-temperature null test, reversed temperature ordering and a thermal gradient on two mutually visible faces.
- **Published coupled case.** Reproduce [Ansys VM230](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/ans_vm/Hlp_V_VM230.html). The [input listing](https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/ans_vm/Hlp_V_VM230TXT.html) uses solved surface temperatures to compute a comparison flux. Obtain an independent target by solving the two conduction laws and radiation law simultaneously.

For VM230 use concentric shells at radii 0.5–1 and 2–2.5 m, k = 1 W/(m K), bounding temperatures 100 and 1,000 K, and gap emissivities 0.5 and 0.4 respectively. For inward heat flux magnitude q on the 1 m sphere, in SI units,

```text
T₁ = 100 + q                 T₂ = 1000 − 0.1 q
q = σ (T₂⁴ − T₁⁴) / [1/0.5 + (1/2)² (1/0.4 − 1)]
```

With holdmydewar's σ, q = **808.09588046 W/m²**, T₁ = 908.09588046 K and T₂ = 919.19041195 K. The flux at 2 m is q/4. The existing radial network reproduces this reference using view-factor rows `[0, 1]` and `[0.25, 0.75]` and a 10⁻⁸ W balance tolerance. With the listing's rounded σ of 5.67 × 10⁻⁸ W/(m² K⁴), q becomes 808.09521287 W/m². Remesh the curved surfaces and compare both interface temperatures, area-mean fluxes, spatial variation and total power against the analytical limit. No commercial solver has been run for this plan.
