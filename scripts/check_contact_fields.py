"""Compare the contact temperatures and powers on two solids.

The independent calculation uses the same meshes and contact areas as holdmydewar.
"""

import sys
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag
from shapely import Polygon
from skfem import Basis, ElementTetP1, MeshTet, asm
from skfem.models.poisson import laplace

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))

import contact_strip
import holdmydewar as hmd


def problem(seed, nonlinear):
    rng = np.random.default_rng(seed)
    meshes, planar = [], []
    length, width = 0.04, 0.016
    rotation, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    for i, (grid, node) in enumerate([((3, 2, 1), "hot"), ((4, 3, 1), "cold")]):
        part = contact_strip.strip(
            length=length, width=width, thickness=0.005, grid=grid
        )["meshes"][0]
        part["name"] = node
        part["tolerance"] = 1e-11
        conductivity = rng.uniform(2, 10)
        part["material"] = (
            dict(kind="power", k_ref_w_mk=conductivity, t_ref_k=10, exponent=1)
            if i == 0 and nonlinear
            else dict(kind="constant", k_w_mk=conductivity)
        )
        v = np.array(part["vertices_m"])
        if i:
            v[:, 2] *= -1
        x = length if i else 0
        part["ports"] = [
            dict(node=node, vertices=np.flatnonzero(v[:, 0] == x).tolist())
        ]
        for j, total in enumerate([length, width]):
            inner = (v[:, j] > 0) & (v[:, j] < total)
            v[inner, j] += rng.uniform(-0.1, 0.1, inner.sum()) * total / grid[j]
        v[:, 2] *= rng.uniform(0.85, 1.15, len(v))
        planar.append(v[:, :2].copy())
        part["vertices_m"] = (v @ rotation + np.array([0.08, -0.07, 0.03])).tolist()
        meshes.append(part)
    joint = {
        "name": "interface",
        "from": dict(mesh="hot", patch="underside"),
        "to": dict(mesh="cold", patch="underside"),
        "h_w_m2k": 10 ** rng.uniform(1.5, 3.6),
    }
    if nonlinear:
        joint["temperature"] = dict(t_ref_k=10, exponent=1, min_k=1, max_k=40)
    return (
        dict(
            network=dict(
                nodes=[dict(name="hot", fixed_k=16), dict(name="cold", fixed_k=6)]
            ),
            contacts=[joint],
            meshes=meshes,
            options=dict(max_levels=1, include_fields=True),
        ),
        planar,
    )


def traces(meshes, planar):
    # Use the original planar coordinates before the rigid transform. Integrate
    # the common polygons using a square-to-triangle map with its Jacobian.
    n = sum(map(len, planar))
    u, w = np.polynomial.legendre.leggauss(3)
    u = (u + 1) / 2
    rows = []
    for a in meshes[0]["patches"][0]["triangles"]:
        for b in meshes[1]["patches"][0]["triangles"]:
            left, right = planar[0][a], planar[1][b]
            overlap = Polygon(left).intersection(Polygon(right))
            if overlap.area <= 1e-21:
                continue
            poly = np.array(overlap.exterior.coords)[:-1]
            for i in range(1, len(poly) - 1):
                base, p, q = poly[[0, i, i + 1]]
                jac = abs(np.linalg.det(np.stack([p - base, q - base])))
                for j, x in enumerate(u):
                    for k, y in enumerate(u):
                        xy = base + (p - base) * x + (q - base) * y * (1 - x)
                        rows.append((xy, jac * (1 - x) * w[j] * w[k] / 4, a, b))
    weights = np.array([row[1] for row in rows])
    np.testing.assert_allclose(weights.sum(), 0.04 * 0.016, rtol=1e-12)
    basis = np.zeros((2, len(rows), n))
    for i, (xy, _, a, b) in enumerate(rows):
        for side, ids in enumerate([a, b]):
            matrix = np.column_stack([planar[side][ids], np.ones(3)])
            indices = np.array(ids) + (len(planar[0]) if side else 0)
            basis[side, i, indices] = np.linalg.solve(matrix.T, [*xy, 1])
    return weights, basis[0], basis[1]


def reference(model, planar):
    first, second = model["meshes"]
    n1, n2 = map(len, planar)
    clamps = np.r_[
        first["ports"][0]["vertices"],
        n1 + np.array(second["ports"][0]["vertices"]),
    ]
    free = np.setdiff1d(np.arange(n1 + n2), clamps)
    blocks = []
    for m in model["meshes"]:
        tet = MeshTet(np.array(m["vertices_m"]).T, np.array(m["tetrahedra"]).T)
        blocks.append(asm(laplace, Basis(tet, ElementTetP1())).toarray())
    stiffness = block_diag(*blocks)
    weights, left, right = traces([first, second], planar)
    law = model["contacts"][0]
    nonlinear = "temperature" in law
    h = law["h_w_m2k"]
    k1 = first["material"]
    k2 = second["material"]["k_w_mk"]
    t = np.full(n1 + n2, 11.0)
    t[clamps] = np.where(clamps < n1, 16.0, 6.0)
    for _ in range(20):
        a, b = left @ t, right @ t
        if nonlinear:
            flux = h * (a**2 - b**2) / 20
            slope = h / 10 * (a[:, None] * left - b[:, None] * right)
            k = np.r_[k1["k_ref_w_mk"] * t[:n1] / 10, np.full(n2, k2)]
            potential = k * t
            potential[:n1] /= 2
        else:
            flux = h * (a - b)
            slope = h * (left - right)
            k = np.r_[np.full(n1, k1["k_w_mk"]), np.full(n2, k2)]
            potential = k * t
        residual = stiffness @ potential + (left - right).T @ (weights * flux)
        if np.max(abs(residual[free])) < 1e-12:
            return t, weights @ flux
        jac = stiffness * k + (left - right).T @ (weights[:, None] * slope)
        t[free] -= np.linalg.solve(jac[np.ix_(free, free)], residual[free])
    raise RuntimeError("independent reference did not converge")


def main():
    for nonlinear in (False, True):
        errors = []
        for seed in range(12):
            model, planar = problem(3100 + seed, nonlinear)
            exact, q = reference(model, planar)
            # Compare identical meshes. No spatial-convergence claim here.
            report = hmd.contacts(model, require_converged=False)
            if report["converged"] or len(report["levels"]) != 1:
                raise AssertionError("unexpected refinement status")
            fields = report["fields"]
            t = np.r_[fields["hot"]["temperature_k"], fields["cold"]["temperature_k"]]
            joint = report["contacts"]["interface"]
            power = report["solution"]["nodes"]["cold"]["load_w"]
            errors.append(
                (max(abs(t - exact)), abs(q - joint["heat_w"]), abs(q - power))
            )
        maxima = np.max(errors, axis=0)
        print(
            f"Maximum absolute errors for 12 {'nonlinear' if nonlinear else 'linear'} pairs\n"
            f"  Vertex temperature   {maxima[0]:.4g} K\n"
            f"  Joint heat flow      {maxima[1]:.4g} W\n"
            f"  Heat load on sink    {maxima[2]:.4g} W"
        )
        if not np.all(maxima < [1e-7, 1e-8, 1e-8]):
            raise SystemExit("independent contact field check failed")


if __name__ == "__main__":
    main()
