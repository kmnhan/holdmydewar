"""Compare temperatures in the LS-DYNA 012 stepped shell at different mesh sizes.

See docs/contact-validation.md for the contact coefficients and reference values.
"""

import argparse
import math
import sys
from itertools import permutations
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.special import ive, kve

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))

import holdmydewar as hmd


def axisymmetric(n, h):
    """Independent bilinear rectangles on the r,z section. n cells per metre."""
    blocks, contributions = [], []
    offset = 0
    for layer, length in enumerate([2, 3, 3]):
        grid = np.arange(offset, offset + (length * n + 1) * (n + 1))
        grid = grid.reshape(length * n + 1, n + 1)
        blocks.append(grid)
        cells = np.stack(
            [grid[:-1, :-1], grid[:-1, 1:], grid[1:, 1:], grid[1:, :-1]], axis=-1
        ).reshape(-1, 4)
        inner_radius = layer + 1 + (cells[:, 0] - offset) % (n + 1) / n
        stiffness = np.zeros((len(cells), 4, 4))
        for u in [-1 / math.sqrt(3), 1 / math.sqrt(3)]:
            for v in [-1 / math.sqrt(3), 1 / math.sqrt(3)]:
                gradient = (
                    np.array(
                        [[v - 1, 1 - v, 1 + v, -1 - v], [u - 1, -1 - u, 1 + u, 1 - u]]
                    )
                    / 4
                )
                r = inner_radius + (u + 1) / (2 * n)
                stiffness += r[:, None, None] * 2 * math.pi * (gradient.T @ gradient)
        contributions.append((cells, stiffness))
        if layer:
            r = layer + 1
            a = blocks[layer - 1][:, -1]
            b = grid[: len(a), 0]
            pair = np.stack([a[:-1], a[1:], b[:-1], b[1:]], axis=-1)
            mass = np.array([[2, 1], [1, 2]]) / 6
            contact = (
                h[layer - 1]
                * 2
                * math.pi
                * r
                / n
                * np.block([[mass, -mass], [-mass, mass]])
            )
            contributions.append((pair, np.tile(contact, (len(pair), 1, 1))))
        offset += grid.size
    ids = np.concatenate([r for r, _ in contributions], axis=0)
    weights = np.concatenate([s for _, s in contributions], axis=0)
    i, j = np.broadcast_arrays(ids[:, :, None], ids[:, None, :])
    mat = coo_matrix(
        (weights.ravel(), (i.ravel(), j.ravel())), shape=(offset, offset)
    ).tocsr()
    free = np.setdiff1d(np.arange(offset), blocks[0][:, 0])
    rhs = np.zeros(offset)
    outer = blocks[-1][:, -1]
    rhs[outer] = 20 * 2 * math.pi * 4 / n
    rhs[outer[[0, -1]]] *= 0.5
    sol = np.zeros(offset)
    sol[free] = spsolve(mat[free][:, free], rhs[free])
    return sol[outer[::n]]


def stiffness(lo, hi, lam):
    """Map the two boundary temperatures to r times the outward derivatives."""
    # Exponentially scaled K0 and I0 keep high axial modes representable.
    a, b = lo * lam, hi * lam
    e = np.exp(a - b)
    values = np.array(
        [[kve(0, a), ive(0, a) * e], [kve(0, b) * e, ive(0, b)]]
    ).transpose(2, 0, 1)
    normal = np.array(
        [[a * kve(1, a), -a * ive(1, a) * e], [-b * kve(1, b) * e, b * ive(1, b)]]
    ).transpose(2, 0, 1)
    return normal @ np.linalg.inv(values)


def modal(n, h):
    """Cosine modes along z and exact radial solutions within each shell."""
    i = np.arange(n + 1)
    j = np.arange(1, 3 * n + 1)
    # Inner shell, zero temperature at r=1. Impedance at r=2 per unit flux.
    inner = np.r_[2 * np.log(2), 2 / stiffness(1, 2, i[1:] * np.pi / 2)[:, 1, 1]]
    # Outer shells. No nonuniform component of the imposed flux at r=4.
    outer = np.zeros((len(j), 4, 4))
    outer[:, :2, :2] = stiffness(2, 3, j * np.pi / 3)
    outer[:, 2:, 2:] = stiffness(3, 4, j * np.pi / 3)
    outer[:, 1:3, 1:3] += 3 * h[1] * np.array([[1, -1], [-1, 1]])
    response = 2 * np.linalg.inv(outer)[:, :, 0]
    # Project flux supported on z in [0,2] onto the normalized modes on
    # [0,3]. The exposed metre beyond the step is insulated.
    f = (2 / 3) * j[:, None]
    project = (np.sinc(f + i) + np.sinc(f - i)) * np.sqrt(2 / 3)
    project[:, 0] /= np.sqrt(2.0)
    impedance = np.diag(inner + 1 / h[0]) + project.T @ (response[:, 0, None] * project)
    # Power conservation fixes the mean inward flux at r=2 to 60 W/m².
    flux = np.r_[60 * np.sqrt(2.0), np.zeros(n)]
    flux[1:] = np.linalg.solve(impedance[1:, 1:], -impedance[1:, 0] * flux[0])
    base = (impedance[0, :] @ flux) / np.sqrt(2.0)
    average = base + 80 * (np.log(2) + 1 / (3 * h[1]))
    coeff = -response[:, -1] * (project @ flux)
    z = np.arange(4)
    samples = average + np.sqrt(2 / 3) * np.cos(np.pi * z[:, None] * j / 3) @ coeff
    return samples, average


def sector(n, angle_deg, h, graded):
    """Tetrahedral wedge. Grade the initial spacing toward the end of the joint."""
    angle = math.radians(angle_deg)
    parts, contacts, samples = [], [], []
    dr, da, dz = 1, n + 1, 2 * (n + 1)
    for layer, length in enumerate([2, 3, 3]):
        vertices, cells = [], []
        patches = {"inside": [], "outside": []}
        for iz in range(length * n + 1):
            z = iz / n
            if graded and z >= 1:
                z = 2 + math.copysign((z - 2) ** 2, z - 2)
            for ia in [0, 1]:
                a = ia * angle
                for ir in range(n + 1):
                    v = len(vertices)
                    x = ir / n
                    if graded:
                        x = [1 - (1 - x) ** 2, x * x, x][layer]
                    r = 1 + layer + x
                    vertices.append([r * math.cos(a), r * math.sin(a), z])
                    if layer == 2 and ir == n and iz % n == 0:
                        samples.append(v)
                    if iz == length * n or ia == 1:
                        continue
                    if ir in (0, n) and (layer != 1 or ir != 0 or iz < 2 * n):
                        patch = patches["inside" if ir == 0 else "outside"]
                        patch.extend(
                            [[v, v + da, v + da + dz], [v, v + dz, v + da + dz]]
                        )
                    if ir < n:
                        for p, q, _ in permutations((dr, da, dz)):
                            cells.append([v, v + p, v + p + q, v + dr + da + dz])
        ports = []
        if layer == 0:
            del patches["inside"]
            ports.append(dict(node="cold", vertices=list(range(0, len(vertices), da))))
        else:
            contacts.append(
                {
                    "name": f"joint{layer}",
                    "from": dict(mesh=f"body{layer}", patch="inside"),
                    "to": dict(mesh=f"body{layer - 1}", patch="outside"),
                    "h_w_m2k": h[layer - 1],
                }
            )
        parts.append(
            dict(
                name=f"body{layer}",
                vertices_m=vertices,
                tetrahedra=cells,
                ports=ports,
                patches=[
                    dict(node=k, kind="surface", triangles=faces)
                    for k, faces in patches.items()
                ],
                material=dict(kind="constant", k_w_mk=1.0),
                tolerance=1e-9,
                max_iterations=8500,
            )
        )
    # The wedge has planar facets. Use their actual area for the prescribed flux.
    power = 20 * 8 * math.sin(angle / 2) * 3
    model = dict(
        meshes=parts,
        contacts=contacts,
        network=dict(
            nodes=[
                dict(name="cold", fixed_k=273.15),
                dict(name="outside", initial_k=410, power_w=power),
            ]
        ),
        options=dict(
            max_levels=3 if graded else 1,
            include_fields=True,
            refinement="uniform",
            temperature_tolerance_k=1.0,
            relative_heat_tolerance=0.01,
        ),
    )
    result = hmd.contacts(model, require_converged=graded)
    for c in result["contacts"].values():
        np.testing.assert_allclose(c["heat_w"], power, rtol=2e-7)
    t = np.array(result["fields"]["body2"]["temperature_k"])
    probes = t[samples].reshape(4, 2).mean(axis=1) - 273.15
    mean = result["solution"]["nodes"]["outside"]["temperature_k"] - 273.15
    print(
        f"3D wedge {angle_deg}°, n={n}, {result['stop_reason']}, "
        f"four stations {probes.mean():.6f} °C, area mean {mean:.6f} °C"
    )
    for level in result["levels"][1:]:
        change = level["change"]
        print(
            f"  {level['tetrahedra']} cells, change {change['temperature_k']:.4f} K, "
            f"power change / tolerance {change['heat_ratio']:.4f}"
        )
    return probes, mean


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--full",
        action="store_true",
        help="Repeat the calculation with half the wedge angle.",
    )
    args = parser.parse_args()
    h = (1000.0, 1000.0)
    total = (1000 / (8 * math.pi), 1000 / (18 * math.pi))
    coarse = axisymmetric(1, h)
    alternative = axisymmetric(1, total)
    print(
        "LS-DYNA 012  Published mean temperature at four stations 143.5 °C\n"
        f"  Eight elements with h = 1000 W/(m² K)  {coarse.mean():.6f} °C\n"
        f"  Eight elements with G = 1000 W/K       {alternative.mean():.6f} °C"
    )
    np.testing.assert_allclose(coarse.mean(), 143.5, rtol=0, atol=0.01)
    expected, area_mean = modal(1024, h)
    earlier, _ = modal(512, h)
    print(f"Modal reference {expected.mean():.6f} °C, area mean {area_mean:.6f} °C")
    np.testing.assert_allclose(earlier, expected, rtol=0, atol=0.0002)
    previous = np.inf
    for n in [1, 4, 16, 64]:
        temps = axisymmetric(n, h)
        error = np.max(np.abs(temps - expected))
        print(
            f"Axisymmetric model, n={n:2d}  Mean at four stations {temps.mean():.6f} °C"
        )
        if error >= previous:
            raise AssertionError(
                "axisymmetric refinement did not improve the four stations"
            )
        previous = error
    np.testing.assert_allclose(temps, expected, rtol=0, atol=0.02)
    # An intentionally underresolved single pass makes no convergence claim.
    initial, _ = sector(1, 1, h, False)
    for angle in [1, 0.5] if args.full else [1]:
        final, mean = sector(12, angle, h, True)
        np.testing.assert_allclose(final, expected, rtol=0, atol=0.015)
        np.testing.assert_allclose(mean, area_mean, rtol=0, atol=0.015)
        if np.max(abs(initial - expected)) <= np.max(abs(final - expected)):
            raise AssertionError("the refined wedge did not improve")


if __name__ == "__main__":
    main()
