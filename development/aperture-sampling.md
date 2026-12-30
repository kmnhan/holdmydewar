# Why the aperture sampler conserves heat

The [ray model](../docs/rays.md#small-openings) estimates integrals over uniform launch area and diffuse directions. Sampling extremely small projected areas by chance can produce a zero estimate with a zero empirical standard error. The guided estimator draws an extra sample in a small region and one in its complement. All samples use the same geometry, occlusion tests and material laws.

## One split

Let p be the physical probability density and U the union of selected windows. A proposal first selects window j with probability sⱼ and then draws a point uniformly in that window. Its mixture density q includes every window containing the sampled direction. This is the balance heuristic of [Veach and Guibas, 1995](https://graphics.stanford.edu/papers/combine/).

At a diffuse vertex, p(ω) = max(0, n · ω) / π. For a window of area A at ray distance t, with unit normal m, changing variables from area to solid angle gives

```text
qⱼ(ω) = t² / (A |m · ω|) = t³ / (A |h|)
q(ω)  = Σⱼ sⱼ qⱼ(ω)    summed over every forward intersection
```

Here h is the signed normal distance to the plane. Draw Y from q and set W = p(Y)/q(Y). A draw outside the emitting hemisphere contributes zero. Independently draw Z from p conditioned on missing U by rejection. For an arbitrary transported quantity f, including all occlusions and later reflections,

```text
E[W] = Pₚ(U)
E[W f(Y)] = ∫ᵤ p f
E[(1 − W) f(Z)] = (1 − Pₚ(U)) Eₚ[f | outside U] = ∫outside U p f
```

The weights sum to one for each history. This avoids dividing by a noisy estimate of total energy. The window does not have to match the opening exactly. A target behind a shield sends its ray to the shield.

For window j, use Bⱼ = A |h| / (π d³) where d is the distance to the nearest point of its enclosing rectangle. This bounds p/qⱼ. Prefer small windows until Σ Bⱼ ≤ 1/4. Distribute the remaining selection probability equally over them, so that sⱼ ≥ Bⱼ. Therefore 0 ≤ W ≤ 1 and acceptance for the complementary sample is at least 3/4. When there are no suitable windows, ordinary sampling covers the full hemisphere. [Implementation](../src/rays/aperture.rs)

## Which directions and positions get extra samples?

- On a triangle mesh, remove interior edges of flat patches from the list of candidate rims. Walk unambiguous closed contours and identify inner loops by their signed area relative to a triangle normal. Align a proposal rectangle with the longest edge. The approximate vertex matching used to infer adjacency has no effect on physical ray intersections. [Mesh openings](../src/rays/mesh/rims.rs)
- For a parallel circular obstruction with projected radius r and center offset d, a circle of radius r − d lies inside its silhouette. If this covers more than 80% of the opening radius and leaves a gap, also sample the outer ring uniformly in squared radius. For a rectangular obstruction clip the opening against the exterior of each projected edge and target narrow uncovered strips. Keep the original opening eligible even when an obstacle appears opaque. It can itself radiate or have a hole.
- Two parallel disks can leave only a narrow lens in projection. Construct a box along their projected line of centers. For other pairs, clip one bounding rectangle with the four half planes defined by the other rectangle and the current vertex. The resulting box supplies another proposal. [Projected overlaps](../src/rays/aperture/overlap.rs)
- For three or more stops, a small triangular gap can remain even if every pair overlaps broadly. Clip up to eight compatible projected windows together. Refine parallel circular boundaries with supporting lines that cut away the most distant vertices. For larger arrays, bound each angular footprint on the unit sphere and sort its extent along the widest axis. Search only overlapping intervals. Windows on the same plate require no pair search. [Aperture groups](../src/rays/aperture/groups.rs)
- Construct the mixture before selecting a ray. Randomly dropping a mirror or stop from the candidate list can leave a rare route dependent on an extremely unlikely ordinary ray in some histories. This can yield a substantial underestimate and a misleadingly small empirical error in a finite run.
- A window reflected through a specular plane targets a one-mirror path. Consider every distinct specular panel plane with both endpoints on the same side. The physical ray still has to reach the finite reflecting surface and undergo specular reflection. Complex mirror sequences may require explicit virtual windows.
- A pair of stops can restrict the launch region to a tiny part of a flat surface. For depths z₁ < z₂ and in-plane positions x₁ and x₂, project back to x₁ + z₁(x₁ − x₂)/(z₂ − z₁). Bound these positions with boxes. For large arrays pair each window with up to 16 earlier neighbors in projected angular order. Also add nested boxes around nearby windows to sample the rapid variation of the near-field kernel. For a small parallel opening, doubling the lateral distance in the far tail reduces the integrated contribution per annulus by about a factor of four.
- Apply the same split over area. For an emitting surface of area S, a rectangle of area A has density ratio qⱼ/p = S/A on it. Allocate at least A/S to its selection probability. A point falling in an emitting-panel cutout or beyond a circular edge has zero physical density. The ordinary point is drawn uniformly from the remaining emitting area. Combined with directional sampling, this gives at most four first rays per independent history. [Position sampler](../src/rays/aperture/position.rs)
- On a mesh each triangle has a separate coordinate system. For edges e₁ and e₂, the physical area corresponding to a box Δu × Δv in barycentric coordinates is |e₁ × e₂| Δu Δv. Use that full area in the density and give samples outside u ≥ 0, v ≥ 0, u + v ≤ 1 zero weight. Compute the mixture density from all boxes on the selected triangle. The complementary sample picks triangles by area and rejects points inside selected boxes. This also works on disconnected surfaces with different normals. For large meshes the sampler periodically drops low-priority boxes to bound memory. Ordinary sampling covers discarded regions.

## Reflection and uncertainty

At a material hit, deposit ε times the incoming weight. The remaining energy keeps its specular direction or goes to a diffuse vertex according to the selected finish. Only physical reflectance and the bounce count determine truncation. Even branches below `min_weight` due to sampling alone can contribute.

On one pass, the complementary path continues to split at diffuse vertices. Follow each guided branch to absorption, escape, truncation, or its next diffuse vertex. To avoid an exponential tree, keep one pending diffuse continuation by weighted reservoir sampling. Given pending weights bᵢ, select continuation i with probability bᵢ / Σ bⱼ and carry their sum. Its conditional expected contribution is Σ bᵢ E[fᵢ]. A new pass continues from that vertex. Once the guided-leg limit is reached, all remaining transport follows the original cosine law. [Transport](../src/rays/transport.rs)

Accumulate every branch and bounce of a history before computing its moments. For N histories, the standard error of a mean is the sample standard deviation divided by √N. Source totals and heat-flow errors use whole-history contributions to retain covariance. Neither weighting nor reflection permits interpreting a view factor as a binomial count.

### Unobserved contributions

Each history contributes X in [0,1] to a source. Thus E[X] ≤ P(X > 0). If N independent histories are all zero, the one-sided 95% upper limit for that resolved mean is 1 − 0.05^(1/N). For the trace-wide power limit, allocate the 5% error probability across all sources with nonzero temperature differences before selecting the unseen ones. Sum their absolute heat limits and cap the result by the highest possible single-source power.

For `exchange`, let B be the combined mean resolved area for a pair. Write B = Σ cⱼ E[Xⱼ] with cⱼ the face area times emissivity and the fixed directional combining coefficient. Each emitting face has N independent histories. With C the maximum coefficient, the probability that all contributions are zero is at most exp(−N B/C). The individual upper limit is C ln(20)/N. For the sum of absolute heat flows of unseen pairs, use C ln(20 M)/N with M the total number of pairs and apply the temperature factors separately. [Exchange](../src/rays/exchange.rs)

These are conservative frequentist limits for wholly unseen **resolved** terms. They exclude bounce truncation, errors in geometry and optical properties, and rare paths contributing to a source that already has hits. A deterministic blocked geometry can still have a positive statistical limit. No power is injected into the network by these diagnostics.
