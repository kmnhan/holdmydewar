"""Compare local temperatures and radiation fluxes on a strip below an aperture.

The reference calculation integrates both the opening and the receiver area.
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
import holdmydewar as hmd
from radiation_strip import study

SIGMA = 5.670374419e-8
CENTER = 0.075
ROOM = 520.0
SCREEN = 145.0
BASE = 70.0
STRAP = 0.006
K = 5.0
H = 400.0
EPS = 0.65


def model(fixed):
    m = study(CENTER, grid=(6, 2, 1))
    m["meshes"][0]["material"]["k_w_mk"] = K
    m["contacts"][0]["h_w_m2k"] = H
    m["radiation"]["surfaces"][0]["emissivity"] = EPS
    nodes = [dict(name="room", fixed_k=ROOM), dict(name="mask", fixed_k=SCREEN)]
    m["network"] = dict(nodes=nodes)
    if fixed:
        nodes.append(dict(name="bath", fixed_k=BASE))
    else:
        nodes.extend(
            [dict(name="sink", fixed_k=BASE), dict(name="bath", initial_k=100)]
        )
        m["network"]["links"] = [
            {
                "name": "strap",
                "from": "bath",
                "to": "sink",
                "law": dict(kind="conductance", w_per_k=STRAP),
            }
        ]
    m["options"].update(max_levels=1)
    return m


def square(order):
    x, w = np.polynomial.legendre.leggauss(order)
    u, v = np.meshgrid((x + 1) / 2, (x + 1) / 2)
    return u.ravel(), v.ravel(), np.outer(w, w).ravel() / 4


def triangle(order):
    u, v, w = square(order)
    return np.column_stack(((1 - u) * (1 - v), u, (1 - u) * v)), 2 * (1 - u) * w


def area(points):
    a, b, c = points
    return 0.5 * np.linalg.norm(np.cross(b - a, c - a))


def source(points, order):
    # Direct integral of H²/(πr⁴) over the aperture and test triangle.
    # Square aperture and exterior surface are parallel, 5 mm apart.
    u, v, w = square(order)
    x = CENTER + 0.01 * (u - 0.5)
    y = 0.005 + 0.01 * v
    b, d = triangle(order)
    p = b @ points
    gap2 = 0.005**2
    distance2 = gap2 + (p[:, 0, None] - x) ** 2 + (p[:, 1, None] - y) ** 2
    opening = gap2 * 0.01**2 / np.pi * ((1 / distance2**2) @ w)
    flux = EPS * SIGMA * (SCREEN**4 + opening * (ROOM**4 - SCREEN**4))
    return area(points) * (b.T @ (flux * d))


def dense(m, fixed, order):
    mesh = m["meshes"][0]
    points = np.array(mesh["vertices_m"])
    joint, top = (np.asarray(p["triangles"]) for p in mesh["patches"])
    n = len(points)
    # Keep a separate bath equation, including for the Dirichlet case.
    k = np.zeros((n + 1, n + 1))
    rhs = np.zeros(n + 1)
    for tet in mesh["tetrahedra"]:
        coeff = np.column_stack((np.ones(4), points[tet]))
        gradients = np.linalg.inv(coeff)[1:]
        volume = abs(np.linalg.det(coeff)) / 6
        k[np.ix_(tet, tet)] += K * volume * (gradients.T @ gradients)
    for tri in joint:
        g = H * area(points[tri])
        k[np.ix_(tri, tri)] += g * (np.eye(3) + 1) / 12
        k[tri, n] -= g / 3
        k[n, tri] -= g / 3
        k[n, n] += g
    if fixed:
        k[n, :] = 0
        k[n, n] = 1
        rhs[n] = BASE
    else:
        k[n, n] += STRAP
        rhs[n] = STRAP * BASE
    incoming = []
    for tri in top:
        q = source(points[tri], order)
        rhs[tri] += q
        incoming.append(q.sum())
    b, w = triangle(4)
    t = np.full(n + 1, 150.0)
    for _ in range(20):
        r = k @ t - rhs
        jac = k.copy()
        flux = []
        for i, tri in enumerate(top):
            a = area(points[tri])
            local = b @ t[tri]
            emit = EPS * SIGMA * w * local**4
            r[tri] += a * (b.T @ emit)
            jac[np.ix_(tri, tri)] += a * (
                b.T @ ((4 * EPS * SIGMA * w * local**3)[:, None] * b)
            )
            flux.append(incoming[i] / a - emit.sum())
        if np.max(np.abs(r)) < 1e-12:
            return t, np.asarray(flux)
        t -= np.linalg.solve(jac, r)
    raise RuntimeError("dense Newton solve failed")


def check(fixed):
    m = model(fixed)
    previous = dense(m, fixed, 18)
    t, flux = dense(m, fixed, 26)
    uncertainty = np.max(np.abs(previous[0] - t))
    assert uncertainty < 2e-6, uncertainty
    assert np.max(np.abs(previous[1] - flux)) < 1e-4
    r = hmd.coupled(m, require_converged=False)
    assert r["stop_reason"] == "max_levels"
    result = r["fields"]["strip"]
    face = r["radiation"]["surfaces"]["strip.exposed"]
    t_solver = np.r_[
        result["temperature_k"], r["solution"]["nodes"]["bath"]["temperature_k"]
    ]
    dt = np.max(np.abs(t_solver - t))
    dq = np.max(np.abs(np.array(face["flux_w_m2"]) - flux))
    assert face["heating_w"] > 0.2 and face["cooling_w"] > 0.05
    assert face["emitted_w"] > 0.08
    assert abs(r["radiation"]["part_balances"]["strip"]["imbalance_w"]) < 1e-8
    assert np.min(flux) < 0 and np.max(flux) > 0
    print(
        f"{'Fixed' if fixed else 'Free'} mount  {t[-1]:.7f} K, peak temperature {max(t):.7f} K\n"
        f"  Absorbed power {face['absorbed_w']:.8f} W, emitted power {face['emitted_w']:.8f} W\n"
        f"  Maximum errors {dt:.4g} K and {dq:.4g} W/m²\n"
        f"  Change in reference temperature {uncertainty:.3g} K"
    )
    assert dt < 2e-5 and dq < 2e-4


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable numerical checks")
    check(True)
    check(False)
