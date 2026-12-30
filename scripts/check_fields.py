"""Compare vertex temperatures, heat fluxes and terminal powers with an independent solution."""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))

import heated_part
import holdmydewar as hmd


def specimen(rng, clamps):
    m = heated_part.bar()
    v = np.array(m["vertices_m"])
    cold = np.flatnonzero(v[:, 0] == 0)
    warm = np.flatnonzero(v[:, 0] == 0.1)
    # Identify exterior triangles on the two ends and part of the bottom
    # from the undeformed geometry. Then perturb, shear and rotate the bar.
    cells = np.array(m["tetrahedra"])
    faces = np.vstack([np.delete(cells, i, axis=1) for i in range(4)])
    xyz = v[faces]
    left = faces[(xyz[:, :, 0] == 0).all(axis=1)]
    right = faces[(xyz[:, :, 0] == 0.1).all(axis=1)]
    bottom = faces[
        (xyz[:, :, 2] == v[:, 2].min()).all(axis=1) & (xyz[:, :, 0].mean(axis=1) < 0.04)
    ]
    v += rng.uniform(-0.0006, 0.0006, size=v.shape)
    rotation, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    v = v @ (np.eye(3) + 0.11 * rng.normal(size=(3, 3))) @ rotation
    m["vertices_m"] = v.tolist()
    m["ports"] = [
        dict(node="left", vertices=cold.tolist()),
        dict(node="right", vertices=warm.tolist()),
    ][:clamps]
    ends = [
        dict(kind="surface", node="left", triangles=left.tolist()),
        dict(kind="surface", node="right", triangles=right.tolist()),
    ]
    m["patches"] = [
        *ends[clamps:],
        dict(kind="surface", node="bottom", triangles=bottom.tolist()),
        dict(
            kind="volume",
            node="heater",
            elements=rng.choice(len(cells), 91, replace=False).tolist(),
        ),
    ]
    return m


def reference(mesh, targets):
    v = np.array(mesh["vertices_m"])
    tet = np.array(mesh["tetrahedra"])
    x = np.ones((len(tet), 4, 4))
    x[:, :, 1:] = v[tet]
    volume = abs(np.linalg.det(x)) / 6
    gradient = np.linalg.inv(x)[:, 1:, :]
    stiffness = np.zeros((len(v), len(v)))
    local = gradient.transpose(0, 2, 1) @ gradient * volume[:, None, None]
    np.add.at(stiffness, (tet[:, :, None], tet[:, None, :]), local)

    # K u = B q and B.T u = target. One constraint per isothermal
    # vertex, one per weighted patch. No gauge choice or condensation.
    columns = []
    rhs = []
    owners = []
    for port in mesh["ports"]:
        for i in port["vertices"]:
            c = np.zeros(len(v))
            c[i] = 1
            columns.append(c)
            rhs.append(targets[port["node"]])
            owners.append(port["node"])
    for p in mesh["patches"]:
        if p["kind"] == "surface":
            ids = np.array(p["triangles"])
            a, b, c = np.moveaxis(v[ids], 1, 0)
            measure = np.linalg.norm(np.cross(b - a, c - a), axis=1) / 2
        else:
            ids = tet[p["elements"]]
            measure = volume[p["elements"]]
        col = np.zeros(len(v))
        np.add.at(col, ids, measure[:, None])
        columns.append(col / col.sum())
        rhs.append(targets[p["node"]])
        owners.append(p["node"])
    b = np.array(columns).T
    matrix = np.block([[stiffness, -b], [b.T, np.zeros((len(rhs), len(rhs)))]])
    state = np.linalg.solve(matrix, np.r_[np.zeros(len(v)), rhs])
    u, q = state[: len(v)], state[len(v) :]
    # Synthetic law k=0.4T, so the potential is 0.2T².
    temperature = np.sqrt(u / 0.2)
    flux = -np.einsum("ijk,ik->ij", gradient, u[tet])
    loads = np.array([q[np.array(owners) == n].sum() for n in targets])
    return temperature, flux, loads


def main():
    rng = np.random.default_rng(4406)
    maxima = np.zeros(3)
    cases = 0
    for clamps in range(3):
        for _ in range(8):
            mesh = specimen(rng, clamps)
            targets = dict(
                zip(
                    ("left", "right", "bottom", "heater"),
                    rng.uniform(19, 21, 4),
                    strict=True,
                )
            )
            truth = reference(mesh, targets)
            t = {n: float(np.sqrt(u / 0.2)) for n, u in targets.items()}
            net = dict(
                nodes=[dict(name=n, fixed_k=tk) for n, tk in t.items()],
                solids=[hmd.reduce_mesh(mesh)["solid"]],
            )
            s = hmd.solve(net)
            for f in (hmd.field_from_solution(mesh, s), hmd.field(mesh, t)):
                values = (
                    f["temperature_k"],
                    f["heat_flux_w_m2"],
                    [f["port_heat_w"][n] for n in t],
                )
                errors = [
                    np.max(np.abs(expected - actual))
                    for expected, actual in zip(truth, values, strict=True)
                ]
                maxima = np.maximum(maxima, errors)
                cases += 1
    print(
        f"Maximum absolute errors for {cases} comparisons on 24 distorted parts\n"
        f"  Vertex temperature   {maxima[0]:.3g} K\n"
        f"  Heat flux component  {maxima[1]:.3g} W/m²\n"
        f"  Terminal power       {maxima[2]:.3g} W"
    )
    if not np.all(maxima < [2e-7, 2e-4, 2e-7]):
        raise SystemExit("field comparison failed")


if __name__ == "__main__":
    main()
