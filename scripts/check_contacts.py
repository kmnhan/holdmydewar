"""Compare joint temperatures and heat flow with analytical and published results.

See docs/contact-validation.md for the test conditions and reference values.
"""

import argparse
import math
import sys
from itertools import permutations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))

import contact_strip
import holdmydewar as hmd


def check(actual, expected, tolerance, quantity):
    if not math.isclose(actual, expected, rel_tol=0, abs_tol=tolerance):
        raise AssertionError(
            f"{quantity}: {actual} vs {expected}, tolerance {tolerance}"
        )


def block_pair(length, side, k, h, cold, hot):
    """Two cuboids meeting at x=0 with matching but oppositely wound faces."""
    meshes = []
    for name, sign in [("cold", -1), ("hot", 1)]:
        vertices = [
            [i * sign * length, j * side, z * side]
            for z in range(2)
            for j in range(2)
            for i in range(2)
        ]
        faces = [[0, 6, 2], [0, 4, 6]] if sign < 0 else [[0, 6, 4], [6, 0, 2]]
        meshes.append(
            dict(
                name=name,
                vertices_m=vertices,
                tetrahedra=[[0, i, i + j, 7] for i, j, _ in permutations((1, 2, 4))],
                ports=[dict(node=name, vertices=[1, 3, 5, 7])],
                patches=[dict(node="end", kind="surface", triangles=faces)],
                material=dict(kind="constant", k_w_mk=k),
                tolerance=1e-12,
            )
        )
    return {
        "meshes": meshes,
        "contacts": [
            {
                "name": "gap",
                "from": dict(mesh="hot", patch="end"),
                "to": dict(mesh="cold", patch="end"),
                "h_w_m2k": h,
            }
        ],
        "network": {
            "nodes": [dict(name="cold", fixed_k=cold), dict(name="hot", fixed_k=hot)]
        },
    }


def beam():
    # LS-DYNA SOLVE-008 specifies a total 1.84 W/K between beam ends.
    pair = block_pair(1.5, 0.2, 46.0, 1.84 / 0.04, 274.15, 277.15)
    solution = hmd.contacts(pair)
    joint = solution["contacts"]["gap"]
    q = 3 / (2 * 1.5 / (46 * 0.04) + 1 / 1.84)
    tb = joint["to_mean_k"] - 273.15
    check(joint["heat_w"], q, 2e-9, "beam power")
    check(tb, 2.125, 2e-9, "beam temperature vs exact")
    check(tb, 2.122, 0.0031, "beam temperature vs LS-DYNA")
    print(
        f"LS-DYNA 008  Cold side of joint {tb:.8f} °C, heat flow {joint['heat_w']:.6f} W\n"
        "  Analytical temperature 2.125 °C, published temperature 2.122 °C"
    )


def blocks():
    # Abaqus/Standard mgcood1hts. The four field settings select h at
    # successive quarters of the step. Solve each steady state separately.
    for h in [15, 150, 300, 3000]:
        model = block_pair(1, 1, 150, h, 0, 1000)
        report = hmd.contacts(model)
        gap = report["contacts"]["gap"]
        q = 1000 / (2 / 150 + 1 / h)
        check(gap["heat_w"], q, q * 1e-8, "block power")
        check(gap["from_mean_k"], 1000 - q / 150, 2e-7, "hot face")
        check(gap["to_mean_k"], q / 150, 2e-7, "cold face")
        print(
            f"Abaqus gap  h = {h:4d} W/(m² K), heat flow {gap['heat_w']:.7f} W, analytical {q:.7f} W"
        )


FT = 0.3048
BTU_H = 1055.05585262 / 3600
DEG_F = 5 / 9


def fin(nr, na, nz):
    """Ansys VM162. Use the input listing's rounded feet, converted to SI."""
    ri, ro, d = 0.04167 * FT, 0.0625 * FT, 0.005208 * FT
    k = 15 * BTU_H / (FT * DEG_F)
    h = 100 * BTU_H / (FT**2 * DEG_F)
    theta = math.radians(5)
    vertices, elements, cooled = [], [], []
    root = []
    dr, da, dz = 1, nr + 1, (nr + 1) * (na + 1)

    def face(a, u, v):
        cooled.extend([[a, a + u, a + u + v], [a, a + v, a + u + v]])

    for z in range(nz + 1):
        for j in range(na + 1):
            phi = theta * j / na
            for i in range(nr + 1):
                a = len(vertices)
                r = ri + (ro - ri) * i / nr
                vertices.append([r * math.cos(phi), r * math.sin(phi), d * z / nz])
                if i == 0:
                    root.append(a)
                if i < nr and j < na and z < nz:
                    for u, v, _ in permutations((dr, da, dz)):
                        elements.append([a, a + u, a + u + v, a + dr + da + dz])
                if i < nr and j < na and z in (0, nz):
                    face(a, dr, da)
                if i == nr and j < na and z < nz:
                    face(a, da, dz)
    # Node 29 of the published listing is the bottom outer corner at 5°.
    tip = da * (na + 1) - 1
    part = dict(
        name="fin",
        vertices_m=vertices,
        tetrahedra=elements,
        ports=[dict(node="base", vertices=root)],
        patches=[dict(node="cooled", kind="surface", triangles=cooled)],
        material=dict(kind="constant", k_w_mk=k),
    )
    ambient = 273.15 - 32 * DEG_F
    return {
        "network": {
            "nodes": [
                dict(name="base", fixed_k=ambient + 100 * DEG_F),
                dict(name="air", fixed_k=ambient),
            ]
        },
        "meshes": [part],
        "contacts": [
            {
                "name": "film",
                "from": dict(mesh="fin", patch="cooled"),
                "to": dict(node="air"),
                "h_w_m2k": h,
            }
        ],
        "options": dict(
            refinement="uniform",
            temperature_tolerance_k=0.1,
            relative_heat_tolerance=0.002,
            include_fields=True,
        ),
    }, tip


def circular_fin(nr=16, na=4, nz=2):
    case, tip = fin(nr, na, nz)
    report = hmd.contacts(case)
    air = report["solution"]["nodes"]["air"]
    temperature = report["fields"]["fin"]["temperature_k"][tip]
    tip_f = (temperature - air["temperature_k"]) / DEG_F
    q = air["load_w"] * (360 / 5) / BTU_H
    print(f"Ansys VM162   {na} chords   tip {tip_f:.6f} °F   heat {q:.6f} Btu/h")
    check(q, report["contacts"]["film"]["heat_w"] * 72 / BTU_H, 1e-5, "fin power")
    check(tip_f, 52.37, 0.15, "fin tip vs Mechanical APDL")
    check(q, 101.70, 0.15, "fin heat vs Mechanical APDL")
    return tip_f, q


def strip_modes(bi, modes):
    """Transverse eigenfunctions for a Robin contact and an insulated top."""
    for n in range(modes):
        lo, hi = 0.0, math.pi / 2
        for _ in range(60):
            x = 0.5 * (lo + hi)
            if (n * math.pi + x) * math.tan(x) < bi:
                lo = x
            else:
                hi = x
        delta = 0.5 * (lo + hi)
        a = n * math.pi + delta
        norm = 0.5 + math.sin(2 * delta) / (4 * a)
        mean = math.sin(delta) / a
        yield a, mean**2 / norm, math.cos(delta) * mean / norm


def strip_exact(length, k, h, power, modes=512, width=0.02, thickness=0.001):
    """Independent finite-thickness solution. Return heater and far corner rises.

    With z measured from the joint, separate the harmonic temperature as
    cos(a(1-z/d)) cosh(a(L-x)/d)/cosh(aL/d), then expand the constant
    heater temperature and integrate the axial flux to impose total watts.
    """
    modes_q, modes_t = [], []
    for a, weight, bottom in strip_modes(h * thickness / k, modes):
        lam = a * length / thickness
        modes_q.append(a * math.tanh(lam) * weight)
        e = math.exp(-lam)
        modes_t.append(2 * e / (1 + e * e) * bottom)
    rise = power / (k * width * math.fsum(modes_q))
    return rise, rise * math.fsum(modes_t)


def cold_strip(length, h=100, k=100, power=0.010, grid=(10, 2, 1), paired_grid=None):
    case = contact_strip.strip(length=length, h=h, k=k, power=power, grid=grid)
    paired = paired_grid is not None
    if paired:
        # Symmetry about a constant mid-temperature. The jump is twice
        # the excess above the mid-temperature, hence the effective 2h.
        bottom = contact_strip.strip(length=length, k=k, grid=paired_grid)["meshes"][0]
        bottom["name"] = "return"
        bottom["ports"][0]["node"] = "bath"
        for v in bottom["vertices_m"]:
            v[2] = -v[2]
        case["meshes"].append(bottom)
        case["contacts"][0]["to"] = dict(mesh="return", patch="underside")
    effective_h = 2 * h if paired else h
    rise, far = strip_exact(length, k, effective_h, power)
    refined = strip_exact(length, k, effective_h, power, 1024)
    check(rise, refined[0], 1e-10, "series convergence at heater")
    check(far, refined[1], 1e-10, "series convergence at far corner")
    report = hmd.contacts(case)
    ref = 4.0 + rise if paired else 4.0
    hot = report["solution"]["nodes"]["heater"]["temperature_k"]
    joint = report["contacts"]["joint"]
    print(
        f"{'Two strips' if paired else 'Strip'} {length * 1000:3.0f} mm, h = {h:3d} W/(m² K), "
        f"k = {k:3d} W/(m K), {power * 1e3:2.0f} mW, {len(report['levels'])} levels\n"
        f"  Heater {hot:.8f} K, analytical {ref + rise:.8f} K, "
        f"error {(hot - ref - rise) * 1e3:+.5f} mK"
    )
    check(hot, ref + rise, 0.00015, "strip heater")
    check(report["parts"]["strip"]["minimum_k"], ref + far, 0.00015, "strip minimum")
    check(joint["heat_w"], power, power * 1e-6, "joint heat")
    check(
        joint["from_mean_k"] - joint["to_mean_k"],
        power / (h * 0.02 * length),
        1e-7,
        "contact jump",
    )
    check(joint["area_m2"], length * 0.02, 1e-12, "refined area")
    if joint["minimum_flux_w_m2"] <= 0:
        raise AssertionError("passive strip has a reversed local flux")
    return hot, ref + rise


def nonlinear_strip(exponent):
    """Equal powers of temperature in k and h make the exact problem linear in U."""
    model = contact_strip.strip()
    model["meshes"][0]["material"] = dict(
        kind="power", k_ref_w_mk=100, exponent=exponent, t_ref_k=4
    )
    model["contacts"][0]["temperature"] = dict(
        t_ref_k=4, min_k=1, max_k=300, exponent=exponent
    )
    report = hmd.contacts(model)
    rise, far = strip_exact(0.1, 100, 100, 0.010)
    p = exponent + 1

    def temperature(u):
        return 4 * (1 + p * u / 4) ** (1 / p)

    hot = report["solution"]["nodes"]["heater"]["temperature_k"]
    low = report["parts"]["strip"]["minimum_k"]
    check(hot, temperature(rise), 0.0001, "nonlinear strip heater")
    check(low, temperature(far), 0.0001, "nonlinear strip minimum")
    check(report["contacts"]["joint"]["forward_w"], 0.010, 1e-8, "nonlinear heat")
    check(report["contacts"]["joint"]["reverse_w"], 0, 1e-10, "nonlinear reverse heat")
    print(
        f"Nonlinear strip   exponent {exponent:g}   heater {hot:.8f} K"
        f"   exact {temperature(rise):.8f} K"
    )


def reversing_strip():
    """Odd solution about the midplane. Integrate both half-joints separately."""
    model = contact_strip.strip(grid=(10, 2, 1))
    mesh = model["meshes"][0]
    ends = [i + 10 for i in mesh["ports"][0]["vertices"]]
    mesh["ports"].append(dict(node="cold", vertices=ends))
    model["network"]["nodes"] = [
        dict(name="heater", fixed_k=4.1),
        dict(name="cold", fixed_k=3.9),
        dict(name="bath", fixed_k=4.0),
    ]
    # sinh(a(L/2-x)/D) / sinh(aL/(2D)) on the hot half. Integrating it
    # gives (D/a) tanh(aL/(4D)). The cold half has the opposite sign.
    modes = list(strip_modes(0.001, 512))
    end = 0.1 * 100 * 0.02 * math.fsum(a * w / math.tanh(50 * a) for a, w, _ in modes)
    exchanged = (
        0.1
        * 100
        * 0.02
        * 0.001
        * math.fsum(bottom * math.tanh(25 * a) / a for a, _, bottom in modes)
    )
    result = hmd.contacts(model)
    c = result["contacts"]["joint"]
    check(c["heat_w"], 0, 1e-8, "net power on the reversing joint")
    check(c["forward_w"], exchanged, 3e-6, "power from hot half")
    check(c["reverse_w"], exchanged, 3e-6, "power into cold half")
    check(result["solution"]["nodes"]["cold"]["load_w"], end, 3e-6, "end power")
    print(
        f"Heat flow in opposite directions  Net power {c['heat_w']:.3e} W\n"
        f"  Forward {c['forward_w'] * 1e3:.6f} mW, reverse {c['reverse_w'] * 1e3:.6f} mW\n"
        f"  Analytical power {exchanged * 1e3:.6f} mW in each direction"
    )


def uniform_strip(length):
    """Control with one uniform surface load and a single mean-to-bath link."""
    case = contact_strip.strip(length=length, grid=(round(800 * length), 8, 2))
    mesh = case["meshes"][0]
    network = case["network"]
    network["solids"] = [hmd.reduce_mesh(mesh)["solid"]]
    network["nodes"].append(dict(name="underside", initial_k=4.1))
    network["links"] = [
        {
            "name": "joint",
            "from": "underside",
            "to": "bath",
            "law": dict(kind="conductance", w_per_k=100 * 0.02 * length),
        }
    ]
    result = hmd.solve(network)
    check(result["nodes"]["bath"]["load_w"], 0.01, 1e-9, "uniform power")
    t = result["nodes"]["heater"]["temperature_k"]
    minimum = min(hmd.field_from_solution(mesh, result)["temperature_k"])
    print(
        f"Uniform flux control {length * 1000:.0f} mm   heater {t:.8f} K"
        f"   minimum {minimum:.8f} K"
    )
    return t


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--full",
        action="store_true",
        help="Vary the material, heat load and contact geometry.",
    )
    args = parser.parse_args()
    for h in [80, 100, 120] if args.full else [100]:
        short, exact_short = cold_strip(0.05, h=h)
        long, exact_long = cold_strip(0.10, h=h)
        if not long < short:
            raise AssertionError("design ranking reversed")
        check(
            long - short, exact_long - exact_short, 0.0001, "strip temperature benefit"
        )
    cold_strip(0.10, h=50, paired_grid=(10, 2, 1))
    if args.full:
        cold_strip(0.10, h=50, grid=(20, 2, 1), paired_grid=(18, 3, 1))
        cold_strip(0.02)
        cold_strip(0.10, k=600)
        cold_strip(0.10, power=0.001)
        cold_strip(0.10, power=0.025, grid=(20, 3, 1))
        refined, target = cold_strip(0.10, grid=(80, 8, 2))
        short = uniform_strip(0.05)
        long = uniform_strip(0.10)
        print(
            f"Uniform flux control   length effect {(long - short) * 1e3:+.4f} mK"
            f"   100 mm heater error {(long - target) * 1e3:+.4f} mK"
        )
        if abs(refined - target) >= abs(long - target):
            raise AssertionError("local exchange did not improve the heater prediction")
        for exponent in (1, 1.5, 2, 3):
            nonlinear_strip(exponent)
        reversing_strip()
    beam()
    blocks()
    fine = circular_fin()
    if args.full:
        coarse = circular_fin(na=2)
        check(fine[0], coarse[0], 0.01, "angular geometry error at tip")
        check(fine[1], coarse[1], 0.02, "angular geometry error in heat rate")


if __name__ == "__main__":
    main()
