"""Check local surface radiation against analytical and published results.

See docs/coupled-validation.md for the benchmark inputs, tolerances and results.
"""

import argparse
import math
import statistics
import sys
import time
from itertools import pairwise, product
from pathlib import Path

from mpmath import mp

from radiation_references import (
    PI,
    SIGMA,
    aperture_reference,
    cone_zone_reference,
    fin_reference,
    gradients,
    root,
    sphere_exact,
)

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
import holdmydewar as hmd  # noqa: E402
from radiation_strip import study, tip  # noqa: E402


def mesh(name, layers, faces, node, gap=0, clamp=None):
    """Extrude triangles through layers with consistent diagonals."""
    stride = len(layers[0])
    tets = []
    for i in range(len(layers) - 1):
        for base in faces:
            a, b, c = (k + i * stride for k in sorted(base))
            u, v, w = a + stride, b + stride, c + stride
            tets.extend([[a, b, c, w], [a, b, v, w], [a, u, v, w]])
    vertices = [v for layer in layers for v in layer]
    ids = (
        range(len(vertices))
        if clamp is None
        else range(clamp * stride, (clamp + 1) * stride)
    )
    patch = [[v + gap * stride for v in tri] for tri in faces]
    return dict(
        name=name,
        material=dict(kind="constant", k_w_mk=1),
        vertices_m=vertices,
        tetrahedra=tets,
        ports=[dict(node=node, vertices=list(ids))],
        patches=[dict(node="face", kind="surface", triangles=patch)],
    )


def emitter(name, eps):
    return dict(mesh=name, patch="face", emissivity=eps)


def check_t2():
    # NAFEMS T2 as documented for Abaqus/Standard. Use the published
    # square cross section and ten equal intervals before refinement.
    length, side, k = 0.1, 0.01, 55.6
    coords = [(0, 0), (side, 0), (side, side), (0, side)]
    layers = [[(length * j / 10, y, z) for y, z in coords] for j in range(11)]
    bar = mesh("bar", layers, [(0, 1, 2), (0, 2, 3)], "hot", gap=10, clamp=0)
    bar["material"]["k_w_mk"] = k
    # Match the rounded Stefan constant by preserving the product εσ.
    case = dict(
        network=dict(
            nodes=[dict(name="hot", fixed_k=1000), dict(name="air", fixed_k=300)]
        ),
        meshes=[bar],
        radiation=dict(
            surfaces=[emitter("bar", 0.98 * 5.67e-8 / SIGMA)],
            environment=dict(node="air"),
        ),
        options=dict(include_fields=True),
    )
    exact = root(
        lambda t: k * (1000 - t) / length - 0.98 * 5.67e-8 * (t**4 - 300**4), 300, 1000
    )
    watts = k * side**2 * (1000 - exact) / length
    r = hmd.coupled(case)
    f = r["fields"]["bar"]
    s = r["radiation"]["surfaces"]["bar.face"]
    err = max(
        abs(t - (1000 + (exact - 1000) * x / length))
        for (x, _, _), t in zip(
            f["mesh"]["vertices_m"], f["temperature_k"], strict=True
        )
    )
    print(
        f"NAFEMS T2  {s['mean_k']:.8f} K, analytical {exact:.8f} K, published 927 K\n"
        f"  Heat loss {-s['net_w']:.9f} W, maximum vertex error {err:.3g} K",
        flush=True,
    )
    assert err < 1e-6 and abs(s["mean_k"] - 927) < 0.5
    assert abs(s["net_w"] + watts) < 1e-8
    assert abs(r["solution"]["nodes"]["air"]["load_w"] - watts) < 1e-8
    assert abs(r["solution"]["nodes"]["hot"]["load_w"] + watts) < 1e-8


def check_fin():
    """A nonisothermal emitting face with an independent series solution."""
    case = study(grid=(32, 1, 1))
    case["contacts"] = []
    case["network"]["nodes"] = [
        dict(name="room", fixed_k=40),
        dict(name="mount", fixed_k=300),
    ]
    m = case["meshes"][0]
    end = m["patches"].pop(0)
    ids = sorted({i for face in end["triangles"] for i in face})
    m["ports"] = [dict(node="mount", vertices=ids)]
    m["material"] = dict(kind="power", t_ref_k=300, k_ref_w_mk=12, exponent=3)
    case["radiation"].pop("reservoirs")
    case["radiation"]["surfaces"][0]["emissivity"] = 0.8
    case["options"].update(
        temperature_tolerance_k=0.02, relative_heat_tolerance=1e-4, max_levels=4
    )
    result = hmd.coupled(case)
    f = result["fields"]["strip"]
    s = result["radiation"]["surfaces"]["strip.exposed"]
    coarse, q0, x0 = fin_reference(128)
    exact, power, centroid = fin_reference(256)
    max_error = series_change = 0.0
    for (x, _, z), t in zip(f["mesh"]["vertices_m"], f["temperature_k"], strict=True):
        ref = exact(x, z)
        max_error = max(max_error, abs(t - ref))
        series_change = max(series_change, abs(coarse(x, z) - ref))
    print(
        f"Radiating fin  {result['levels'][-1]['tetrahedra']} cells, "
        f"{s['minimum_k']:.7f} K to {s['maximum_k']:.7f} K\n"
        f"  Maximum temperature error {max_error:.7f} K, series change {series_change:.3g} K\n"
        f"  Heat loss {-s['net_w']:.9f} W, reference {power:.9f} W\n"
        f"  Center of heat loss {s['cooling_centroid_m'][0]:.9f} m, reference {centroid:.9f} m",
        flush=True,
    )
    assert (
        series_change < 1e-9 and abs(q0 - power) < 1e-10 and abs(x0 - centroid) < 1e-10
    )
    assert result["levels"][-1]["refinement"] == "uniform"
    assert result["levels"][-1]["consecutive_passes"] >= 2
    assert max_error < 0.01 and abs(-s["net_w"] / power - 1) < 2e-5
    assert abs(s["cooling_centroid_m"][0] - centroid) < 2e-7
    assert abs(s["net_w"] + result["solution"]["nodes"]["room"]["load_w"]) < 1e-9
    assert abs(result["radiation"]["part_balances"]["strip"]["imbalance_w"]) < 1e-8


def vm107():
    # Preserve the benchmark's approximate Stefan constant and +460 offset
    # by expressing its radiation coefficient in SI. The conversion applies
    # to both heat rate and h. One square foot, as in the vendor input.
    btu = 1055.05585262 / 3600
    ft = 0.3048
    sigma_r = 0.174e-8
    eps = 0.5 * sigma_r * btu / (ft * ft) * (9 / 5) ** 4 / SIGMA
    h = 11.85 * btu * 9 / 5
    coords = [(0, 0), (ft, 0), (ft, ft), (0, ft)]
    layers = [[(x, y, z) for x, y in coords] for z in (0, 0.001)]
    m = mesh("probe", layers, [(0, 1, 2), (0, 2, 3)], "tip")
    nodes = [
        dict(name="gas", fixed_k=(1309 + 460) * 5 / 9),
        dict(name="tip", initial_k=800),
        dict(name="wall", fixed_k=(300 + 460) * 5 / 9),
    ]
    gas = {
        "name": "film",
        "from": "gas",
        "to": "tip",
        "law": dict(kind="conductance", w_per_k=h),
    }
    return dict(
        network=dict(nodes=nodes, links=[gas]),
        meshes=[m],
        radiation=dict(surfaces=[emitter("probe", eps)], environment=dict(node="wall")),
    )


def check_107():
    r = hmd.coupled(vm107())
    t = r["solution"]["nodes"]["tip"]["temperature_k"] * 9 / 5 - 460
    heat = r["solution"]["links"]["film"]["heat_w"] * 3600 / 1055.05585262
    exact = root(
        lambda f: 11.85 * (1309 - f) - 0.5 * 0.174e-8 * ((f + 460) ** 4 - 760**4),
        300,
        1309,
    )
    print(
        f"VM107  {t:.8f} °F, {heat:.7f} Btu/h\n"
        f"  Analytical temperature {exact:.8f} °F\n"
        "  Published values 999.95 °F and 3662.24 Btu/h",
        flush=True,
    )
    assert (
        abs(t - exact) < 1e-6
        and abs(t - 999.95) < 0.005
        and abs(heat - 3662.24) < 0.005
    )


# Round the benchmark coordinates to binary64 only after evaluating the
# projection. A last-bit change in a vertex can change long reflection paths.
@mp.workdps(50)
def vm147(n=50, rays=32768, seed=125):
    r, s, h = 0.075, 0.050, 0.075

    step = mp.mpf(2) / n
    circle = [(mp.cospi(i * step), mp.sinpi(i * step)) for i in range(n)]

    def ring(radius, z):
        return [(float(radius * x), float(radius * y), z) for x, y in circle]

    disk = [(n, i, (i + 1) % n) for i in range(n)]

    def cap(name, radius, z, toward):
        layers = [[*ring(radius, t), (0.0, 0.0, t)] for t in (z, z + toward)]
        return mesh(name, layers, disk, name)

    layers = [ring(r + d, 0) + ring(s + d, h) for d in (0, 0.002)]
    sides = []
    for i in range(n):
        j = (i + 1) % n
        sides.extend([(i, j, j + n), (i, j + n, i + n)])
    shell = mesh("wall", layers, sides, "wall")
    bottom = cap("base", r, 0, -0.002)
    top = cap("top", s, h, 0.002)
    area = float(n / 2 * mp.sinpi(step) * r * r)
    nodes = [
        dict(name="top", fixed_k=550),
        dict(name="wall", initial_k=750),
        dict(name="base", initial_k=900, power_w=6000 * area),
    ]
    return dict(
        network=dict(nodes=nodes, options=dict(tolerance_w=1e-8)),
        meshes=[bottom, shell, top],
        options=dict(required_passes=1, max_levels=2, temperature_tolerance_k=0.01),
        radiation=dict(
            surfaces=[emitter("base", 0.6), emitter("wall", 0.8), emitter("top", 0.5)],
            sampling=dict(
                rays=rays, max_rays=rays, seed=seed, temperature_se_k=2.0, heat_se_w=0.5
            ),
        ),
    )


def check_147(rays):
    r = hmd.coupled(vm147(rays=rays), require_converged=False)
    t = r["solution"]["nodes"]["base"]["temperature_k"]
    u = r["radiation"]["sampling"]["node_temperature_se_k"].get("base")
    print(
        f"VM147  {t:.5f} K, standard error {u:.5f} K, {r['stop_reason']}\n"
        "  Published temperature 907 K",
        flush=True,
    )
    assert (
        r["converged"] and abs(t - cone_zone_reference()) < 2.0 and abs(t - 907) < 2.0
    )


def outside(vertices, a, b, c, d):
    p = vertices[a]
    u, v, w = ([y - x for y, x in zip(vertices[i], p, strict=True)] for i in (b, c, d))
    normal = [u[i - 2] * v[i - 1] - u[i - 1] * v[i - 2] for i in range(3)]

    def dot(x):
        return sum(y * z for y, z in zip(normal, x, strict=True))

    return dot(p) * dot(w) > 1e-14 * sum(x * x for x in normal)


@mp.workdps(50)
def unit_sphere(n):
    # Weld the six sides of an equiangular cubed sphere by integer coordinates.
    slopes = {i: mp.tan(mp.pi * i / (4 * n)) for i in range(-n, n + 1, 2)}
    vertices, ids, faces = [], {}, []

    def vertex(key):
        if key not in ids:
            v = [slopes[i] for i in key]
            d = mp.norm(v)
            ids[key] = len(vertices)
            vertices.append([float(x / d) for x in v])
        return ids[key]

    for axis, side in product(range(3), (-n, n)):
        for i, j in product(range(-n, n, 2), repeat=2):
            quad = []
            for u, v in [(i, j), (i + 2, j), (i + 2, j + 2), (i, j + 2)]:
                key = [u, v]
                key.insert(axis, side)
                quad.append(vertex(tuple(key)))
            a, b, c, d = quad
            # The four normalized points need not be coplanar. A fixed
            # diagonal can fold a cell inward and create false self-view.
            if outside(vertices, a, b, c, d):
                faces.extend([(a, b, d), (b, c, d)])
            else:
                faces.extend([(a, b, c), (a, c, d)])
    # Every edge must be shared by two locally convex facets.
    adjacent = {}
    for a, b, c in faces:
        for i, j, k in ((a, b, c), (b, c, a), (c, a, b)):
            key = tuple(sorted((i, j)))
            if key in adjacent:
                assert not outside(vertices, i, j, k, adjacent.pop(key))
            else:
                adjacent[key] = k
    assert not adjacent
    assert len(vertices) == 6 * n * n + 2
    return vertices, faces


def vm230(n=4, nr=3, rays=8192, seed=173):
    unit, faces = unit_sphere(n)

    def shell(name, a, b, port, gap):
        # Equal subdivisions of 1/r for the expected harmonic radial field.
        radii = [nr / ((nr - j) / a + j / b) for j in range(nr + 1)]
        layers = [[[r * p for p in v] for v in unit] for r in radii]
        return mesh(name, layers, faces, port, gap=gap, clamp=nr - gap)

    nodes = [dict(name="cold", fixed_k=100), dict(name="hot", fixed_k=1000)]
    return dict(
        network=dict(nodes=nodes, options=dict(tolerance_w=1e-7)),
        meshes=[
            shell("inner", 0.5, 1.0, "cold", nr),
            shell("outer", 2.0, 2.5, "hot", 0),
        ],
        options=dict(required_passes=1, max_levels=1, heat_tolerance_w=0.01),
        radiation=dict(
            surfaces=[emitter("inner", 0.5), emitter("outer", 0.4)],
            sampling=dict(
                rays=rays,
                max_rays=rays,
                seed=seed,
                batches=4,
                temperature_se_k=2.0,
                heat_se_w=3.0,
            ),
        ),
    )


def radial_network():
    """Independent continuum reference using the existing sphere and enclosure laws."""

    def link(name, start, stop, a, b):
        geometry = dict(kind="radial_sphere", inner_radius_m=a, outer_radius_m=b)
        law = dict(
            kind="solid", material=dict(kind="constant", k_w_mk=1), geometry=geometry
        )
        return {"name": name, "from": start, "to": stop, "law": law}

    return dict(
        nodes=[
            dict(name="cold", fixed_k=100),
            dict(name="inner", initial_k=500),
            dict(name="outer", initial_k=800),
            dict(name="hot", fixed_k=1000),
        ],
        links=[
            link("wall_a", "inner", "cold", 0.5, 1),
            link("wall_b", "hot", "outer", 2, 2.5),
        ],
        enclosures=[
            dict(
                name="gap",
                surfaces=[
                    dict(node="inner", area_m2=4 * PI, emissivity=0.5),
                    dict(node="outer", area_m2=16 * PI, emissivity=0.4),
                ],
                view_factors=[[0, 1], [0.25, 0.75]],
            )
        ],
        options=dict(tolerance_w=1e-8),
    )


def spherical_gap(n, rays, eps=(0.5, 0.4), seed=173, compact=True):
    """Enforce spherical symmetry in T only and trace the faceted shells."""
    m = vm230(n, 1, rays, seed)
    net = radial_network()
    net.pop("enclosures")
    m["network"] = net
    for i, side in enumerate(["inner", "outer"]):
        solid = m["meshes"][i]
        solid["ports"] = [
            dict(node=side, vertices=list(range(len(solid["vertices_m"]))))
        ]
        m["radiation"]["surfaces"][i]["emissivity"] = eps[i]
    m["radiation"]["sampling"].update(
        compact_reflections=compact,
        batches=8,
        max_bounces=1024,
        temperature_se_k=0.25,
        heat_se_w=5.0,
    )
    m["options"].update(max_levels=2, required_passes=1)
    return m


def check_radial(n, rays):
    q = sphere_exact()
    exact = hmd.solve(radial_network())
    assert abs(exact["links"]["wall_a"]["heat_w"] / (4 * PI) - q) < 1e-7
    assert abs(exact["nodes"]["inner"]["temperature_k"] - 100 - q) < 1e-7
    assert abs(exact["nodes"]["outer"]["temperature_k"] - 1000 + 0.1 * q) < 1e-7
    r = hmd.coupled(spherical_gap(n, rays))
    a = r["radiation"]["surfaces"]["inner.face"]
    b = r["radiation"]["surfaces"]["outer.face"]
    # Use the actual smooth-sphere area for the radial network heat flux.
    # Report the optical area error separately. The faceted radii still
    # have exactly a 1:2 similarity ratio.
    calc = a["net_w"] / (4 * PI)
    pair = next(
        p
        for p in r["radiation"]["pairs"]
        if p["from"] == "outer.face" and p["to"] == "inner.face"
    )
    coeff = pair["exchange_m2"] / a["area_m2"]
    se = pair["exchange_se_m2"] / a["area_m2"]
    print(
        f"VM230 with spherical symmetry  {calc:.7f} W/m², analytical {q:.7f} W/m²\n"
        f"  Surface temperatures {a['mean_k']:.6f} K and {b['mean_k']:.6f} K\n"
        f"  Effective fraction {coeff:.6f} ± {se:.6f}, analytical {1 / 2.375:.6f}\n"
        f"  Surface area error {100 * (a['area_m2'] / (4 * PI) - 1):+.3f}%",
        flush=True,
    )
    assert abs(calc - q) < 0.25
    assert abs(coeff - 1 / 2.375) < max(5 * se, 0.003)
    assert abs(a["mean_k"] - 100 - calc) < 1e-7
    assert abs(b["mean_k"] - 1000 + 0.1 * calc) < 1e-7
    assert abs(b["net_w"] + a["net_w"]) < 1e-6

    # With black surfaces the first hit is the final one. Check the
    # uncombined directional estimates against the view-factor portion.
    black = hmd.coupled(spherical_gap(n, rays, (1.0, 1.0)))
    p = next(
        p
        for p in black["radiation"]["pairs"]
        if p["from"] == "outer.face" and p["to"] == "inner.face"
    )
    f12 = p["reverse_m2"] / a["area_m2"]
    f21 = p["forward_m2"] / b["area_m2"]
    print(
        f"VM230 black surfaces  F12={f12:.7f}, F21={f21:.7f}, F22={1 - f21:.7f}\n"
        "  Published view factors 0.999, 0.247 and 0.753",
        flush=True,
    )
    assert abs(f12 - 1) < 1e-10
    assert abs(f21 - 0.25) < 5 * math.sqrt(0.25 * 0.75 / rays)


def check_repeatability(rays=4096):
    # Check the SE of solved heat rather than a geometric tally. A fixed
    # coarse discretization keeps mesh bias identical across the seeds.
    observed, bias = {}, {}
    for compact in (True, False):
        q, se, offset = [], [], []
        for seed in range(801, 813):
            m = vm230(4, 3, rays, seed)
            m["radiation"]["sampling"].update(compact_reflections=compact, batches=8)
            r = hmd.coupled(m, require_converged=False)
            d = r["radiation"]["sampling"]
            a = r["radiation"]["surfaces"]["inner.face"]
            assert d["validation_solves"] == 8
            q.append(a["net_w"] / a["area_m2"])
            se.append(d["surface_heat_se_w"]["inner.face"] / a["area_m2"])
            offset.append(d["surface_heat_bias_w"]["inner.face"] / a["area_m2"])
        empirical = statistics.stdev(q)
        estimated = math.sqrt(statistics.mean(v * v for v in se))
        print(
            f"{rays} histories per side, 12 seeds, compact_reflections={compact}\n"
            f"  Mean inner flux {statistics.mean(q):.7f} W/m², standard deviation {empirical:.7f} W/m²\n"
            f"  RMS standard error {estimated:.7f} W/m², mean bias estimate {statistics.mean(offset):.7f} W/m²",
            flush=True,
        )
        assert 0.35 < empirical / estimated < 2.5
        observed[compact] = q
        bias[compact] = offset
    differences = [a - b for a, b in zip(observed[True], observed[False], strict=True)]
    paired_se = statistics.stdev(differences) / math.sqrt(len(differences))
    # Project out the estimated leading nonlinear bias for this comparison
    # only. The solver returns the original balanced field.
    residual = [
        d - (a - b)
        for d, a, b in zip(differences, bias[True], bias[False], strict=True)
    ]
    residual_se = statistics.stdev(residual) / math.sqrt(len(residual))
    print(
        f"Paired flux difference (compact minus full) {statistics.mean(differences):.7f} ± {paired_se:.7f} W/m²\n"
        f"  Residual after bias correction {statistics.mean(residual):.7f} ± {residual_se:.7f} W/m²",
        flush=True,
    )
    assert abs(statistics.mean(differences)) < 0.4 * empirical
    assert abs(statistics.mean(residual)) < 4 * residual_se
    return observed, bias


def check_budget_scaling():
    # In this small sample heat SE alone would pass. The independent
    # bias gate must reject it before a mesh pass can be credited.
    case = vm230(4, 3, 4096, 801)
    case["radiation"]["sampling"].update(batches=8, temperature_se_k=10, heat_se_w=1.25)
    r = hmd.coupled(case, require_converged=False)
    d = r["radiation"]["sampling"]
    assert d["max_heat_se_w"] < 1.25 < d["max_heat_bias_w"]
    assert max(d["max_temperature_se_k"], d["max_temperature_bias_k"]) < 10
    assert r["stop_reason"] == "max_rays" and not r["converged"]
    print(
        f"Seed 801, 4096 histories per side, {r['stop_reason']}\n"
        f"  Maximum heat standard error {d['max_heat_se_w']:.4f} W, "
        f"maximum absolute bias estimate {d['max_heat_bias_w']:.4f} W",
        flush=True,
    )
    coarse, low = check_repeatability(4096)
    fine, high = check_repeatability(16384)
    # Compare the predicted change with a new solve at four times the
    # count. Pair the observations by seed, allowing arbitrary covariance.
    for compact in (True, False):
        change = [b - a for a, b in zip(coarse[compact], fine[compact], strict=True)]
        predicted = [b - a for a, b in zip(low[compact], high[compact], strict=True)]
        difference = [a - b for a, b in zip(change, predicted, strict=True)]
        se = statistics.stdev(difference) / math.sqrt(len(difference))
        ratio = statistics.mean(high[compact]) / statistics.mean(low[compact])
        print(
            f"Four times the ray count, compact_reflections={compact}\n"
            f"  Flux change {statistics.mean(change):.7f} W/m², prediction {statistics.mean(predicted):.7f} W/m²\n"
            f"  Bias ratio {ratio:.4f}",
            flush=True,
        )
        assert abs(statistics.mean(difference)) < 4 * se
        assert 0.1 < ratio < 0.5
        assert statistics.stdev(fine[compact]) < statistics.stdev(coarse[compact])


def reflective_shells(*, compact=True):
    """Use the same multiple-reflection case for reference and wheel checks."""
    return spherical_gap(4, 2048, (0.03, 0.04), compact=compact)


def check_low_emissivity():
    # The exact smooth-sphere diffuse solution tests multiple returns.
    # The two clamped models share every launch and bounce. Compacting
    # repeated returns may only change the sampled location within a part.
    exact = 1 / (1 / 0.03 + 0.25 * (1 / 0.04 - 1))
    values = []
    for compact in (False, True):
        r = hmd.coupled(reflective_shells(compact=compact))
        a = r["radiation"]["surfaces"]["inner.face"]
        p = next(
            p
            for p in r["radiation"]["pairs"]
            if p["from"] == "outer.face" and p["to"] == "inner.face"
        )
        d = r["radiation"]["sampling"]
        value = p["exchange_m2"] / a["area_m2"]
        se = p["exchange_se_m2"] / a["area_m2"]
        values.append((value, a["mean_k"], d["deposits"], d["merged_returns"]))
        assert abs(value - exact) < 5 * se
        assert d["unresolved_bound_w"] < 0.002
        print(
            f"Reflective shells, compact_reflections={compact}, {d['deposits']} deposits\n"
            f"  Effective fraction {value:.8f} ± {se:.8f}, analytical {exact:.8f}\n"
            f"  Maximum temperature standard error {d['max_temperature_se_k']:.5f} K",
            flush=True,
        )
    raw, small = values
    assert abs(raw[0] - small[0]) < 1e-12
    assert abs(raw[1] - small[1]) < 1e-7
    assert small[2] + small[3] == raw[2] and small[2] < raw[2] / 10


def check_230(n, nr, rays):
    t0 = time.perf_counter()
    m = vm230(n, nr, rays)
    m["radiation"]["sampling"]["batches"] = 8
    r = hmd.coupled(m, require_converged=False)
    s = r["radiation"]["surfaces"]
    a, b = s["inner.face"], s["outer.face"]
    q = a["net_w"] / a["area_m2"]
    exact = sphere_exact()
    d = r["radiation"]["sampling"]
    peak_se = d["max_temperature_se_k"]
    outer = -b["net_w"] / b["area_m2"]
    print(
        f"VM230  n={n}, radial={nr}, {rays} histories per side, "
        f"{time.perf_counter() - t0:.2f} s, {r['stop_reason']}\n"
        f"  Mean temperatures (inner, outer)  {a['mean_k']:.5f} K, {b['mean_k']:.5f} K\n"
        f"  Spatial standard deviations      {a['standard_deviation_k']:.4f} K, {b['standard_deviation_k']:.4f} K\n"
        f"  Mean inner flux {q:.5f} W/m² ({100 * (q / exact - 1):+.3f}%), "
        f"outer flux {outer:.5f} W/m²\n"
        f"  Heat flow {a['net_w']:.4f} W, maximum standard error {peak_se:.4f} K\n"
        f"  Maximum bias estimates {d['max_temperature_bias_k']:.4f} K and {d['max_heat_bias_w']:.4f} W",
        flush=True,
    )
    assert abs(a["net_w"] + b["net_w"]) < 1e-6
    assert abs(a["net_w"] - r["solution"]["nodes"]["cold"]["load_w"]) < 0.01
    assert abs(4 * outer - q) < 1e-6
    assert abs(a["mean_k"] - (100 + exact)) < 3
    assert abs(b["mean_k"] - (1000 - 0.1 * exact)) < 1.5
    assert abs(b["net_w"] - r["solution"]["nodes"]["hot"]["load_w"]) < 0.01
    assert r["levels"][-1]["field_residual_w"] < 1e-4
    assert r["stop_reason"] == "max_levels"  # one prescribed mesh per geometry
    assert max(peak_se, d["max_temperature_bias_k"]) < 2.0
    assert max(d["max_heat_se_w"], d["max_heat_bias_w"]) < 3.0
    assert all(
        abs(budget["imbalance_w"]) < 1e-3
        for budget in r["radiation"]["part_balances"].values()
    )
    assert a["minimum_k"] <= a["mean_k"] <= a["maximum_k"]
    if n >= 12:
        assert abs(a["net_w"] / (4 * PI * exact) - 1) < 0.002
        assert abs(a["mean_k"] - 100 - exact) < 0.25
        assert abs(b["mean_k"] - 1000 + 0.1 * exact) < 0.15
        assert max(b["standard_deviation_k"], a["standard_deviation_k"]) < 2.0
    return q


def check_aperture(rays=False, seed=41):
    max_error = max_se = 0.0
    tips = []
    print(f"\nMoving aperture, {'rays' if rays else 'quadrature'}")
    print("Position (mm)    Load (mW)   Mean tip (K)    Error (mK)   Time (s)")
    for i in range(1, 10):
        x = i * 0.01
        power, centroid, mean = aperture_reference(x)
        ref = aperture_reference(x, 24)
        assert abs(ref[2] - mean) < 1e-10
        m = study(x, "rays" if rays else "auto")
        if rays:
            m["radiation"]["sampling"].update(
                rays=400000, max_rays=800000, temperature_se_k=2e-4, seed=seed
            )
        start = time.perf_counter()
        r = hmd.coupled(m)
        s = r["radiation"]["surfaces"]["strip.exposed"]
        temp = tip(r["fields"]["strip"])
        tips.append(temp)
        assert abs(r["radiation"]["part_balances"]["strip"]["imbalance_w"]) < 1e-8
        err = abs(temp - mean) * 1000
        max_error = max(max_error, err)
        print(
            f"{1000 * x:13.0f} {s['net_w'] * 1e3:12.6f} {temp:14.8f} "
            f"{err:13.6f} {time.perf_counter() - start:10.3f}",
            flush=True,
        )
        assert abs(s["net_w"] - power) < (1.5e-5 if rays else 1.1e-8)
        assert abs(s["heating_centroid_m"][0] - centroid) < (3e-5 if rays else 1e-8)
        assert abs(s["net_w"] - r["solution"]["nodes"]["bath"]["load_w"]) < 1e-8
        assert abs(r["radiation"]["imbalance_w"]) < 1e-12
        assert (
            r["parts"]["strip"]["minimum_k"] + 1e-7 >= 4
            and r["parts"]["strip"]["maximum_k"] < 5
        )
        assert err < (1.0 if rays else 0.1)
        if rays:
            d = r["radiation"]["sampling"]
            assert d["stratified_window"] and d["max_temperature_se_k"] < 2e-4
            max_se = max(max_se, d["max_temperature_se_k"])
    shift = tips[-1] - tips[0]
    assert abs(shift - 0.37603696) < (0.002 if rays else 0.0002)
    print(
        f"Maximum tip error {max_error:.6f} mK. Tip change {shift:.8f} K.", flush=True
    )
    if rays:
        print(
            f"Maximum standard error at a vertex or terminal {1000 * max_se:.6f} mK",
            flush=True,
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--full",
        action="store_true",
        help="Include ray calculations for nine aperture positions and finer shell meshes.",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=41,
        help="Set the seed for the aperture study. The default is %(default)s.",
    )
    args = parser.parse_args()
    direct = gradients(48)
    assert max(abs(u - v) for u, v in zip(direct, gradients(80), strict=True)) < 1e-8
    expected = (51.607177842, -51.607177842, -32.560134628)
    assert max(abs(u - v) for u, v in zip(direct, expected, strict=True)) < 1e-8
    print(
        f"Opposite temperature gradients\n"
        f"  Left half {direct[0]:+.8f} W, right half {direct[1]:+.8f} W\n"
        f"  First moment of heat input {direct[2]:+.8f} W m",
        flush=True,
    )
    check_t2()
    check_fin()
    check_107()
    check_147(32768)
    print(
        f"  Three zones with base emissivity 0.6 (input file)   {cone_zone_reference():.5f} K\n"
        f"  Three zones with base emissivity 0.06 (summary)    {cone_zone_reference(0.06):.5f} K"
    )
    check_aperture()
    if args.full:
        check_aperture(True, args.seed)
        check_low_emissivity()
        check_budget_scaling()
    check_radial(*((12, 65536) if args.full else (8, 32768)))
    cases = [(3, 3, 16384), (5, 5, 32768)]
    if args.full:
        cases.extend([(8, 8, 65536), (12, 10, 131072), (16, 14, 131072)])
    err = [abs(check_230(*case) / sphere_exact() - 1) for case in cases]
    assert all(a > b for a, b in pairwise(err))
    assert err[-1] < (0.003 if args.full else 0.035)
    print(
        "All reference checks passed. The finest VM230 mesh gives a mean inner flux error of "
        f"{100 * err[-1]:.3f}%.\n"
        "Each VM230 case uses one mesh. See docs/coupled-validation.md for the mesh and ray studies."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable numerical checks")
    main()
