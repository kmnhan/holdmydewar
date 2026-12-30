"""Verify STEP import, meshing and the analytical temperature field in a bar."""

import json
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import gmsh
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
import holdmydewar as hmd  # noqa: E402


def mesh_bar(directory):
    # Start with a STEP file. Discard the original geometry and all entity
    # numbers so the check uses only what the STEP reader reconstructs.
    step = directory / "bar.step"
    gmsh.model.add("bar")
    gmsh.model.occ.addBox(0, 0, 0, 100, 20, 50)
    gmsh.model.occ.synchronize()
    gmsh.write(str(step))
    gmsh.clear()
    gmsh.model.add("imported")
    gmsh.model.occ.importShapes(str(step))
    gmsh.model.occ.synchronize()
    [(_, volume)] = gmsh.model.getEntities(3)
    gmsh.model.addPhysicalGroup(3, [volume], name="bar")
    for x, name in [(0, "cold"), (100, "warm")]:
        [face] = [
            tag
            for _, tag in gmsh.model.getEntities(2)
            if abs(gmsh.model.occ.getCenterOfMass(2, tag)[0] - x) < 1e-6
        ]
        gmsh.model.addPhysicalGroup(2, [face], name=name)
    gmsh.option.setNumber("Mesh.MeshSizeMax", 12)
    gmsh.option.setNumber("Mesh.ElementOrder", 1)
    gmsh.model.mesh.generate(3)


def check_field(path, *, patch):
    # The same solution follows from a 44 K end face or 4 W of uniform heating.
    command = [
        sys.executable,
        "-m",
        "holdmydewar.import_gmsh",
        str(path),
        "--scale-m",
        "0.001",
        "--material",
        '{"kind":"constant","k_w_mk":10}',
        "--ports",
        "cold",
    ]
    command.extend(["--patches", "warm"] if patch else ["warm"])
    mesh = json.loads(subprocess.check_output(command, cwd=ROOT / "python"))
    part = hmd.reduce_mesh(mesh)
    network = {
        "nodes": [
            {"name": "cold", "fixed_k": 4},
            {"name": "warm", "initial_k": 30, "power_w": 4},
        ],
        "solids": [part["solid"]],
    }
    result = hmd.solve(network)
    field = hmd.field_from_solution(mesh, result)
    check = np.testing.assert_allclose
    check(part["volume_m3"], 1e-4, rtol=1e-10)
    check(part["solid"]["shape_m"], [[0.01]], rtol=1e-8)
    check(result["nodes"]["cold"]["load_w"], 4, rtol=0, atol=1e-8)
    check(field["port_heat_w"]["cold"], -4, rtol=0, atol=1e-8)
    x = np.asarray(mesh["vertices_m"])[:, 0]
    check(field["temperature_k"], 4 + 400 * x, rtol=0, atol=2e-7)
    expected = np.broadcast_to([-4000, 0, 0], (len(mesh["tetrahedra"]), 3))
    check(field["heat_flux_w_m2"], expected, rtol=0, atol=2e-4)


def main():
    gmsh.initialize(["check_gmsh", "-nopopup"], readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("General.NumThreads", 1)
        gmsh.option.setString("Geometry.OCCTargetUnit", "MM")
        with TemporaryDirectory() as folder:
            path = Path(folder) / "bar.msh"
            mesh_bar(path.parent)
            for version in (2.2, 4.1):
                for binary in (0, 1):
                    gmsh.option.setNumber("Mesh.MshFileVersion", version)
                    gmsh.option.setNumber("Mesh.Binary", binary)
                    gmsh.write(str(path))
                    for patch in (False, True):
                        check_field(path, patch=patch)
                    mode = "binary" if binary else "ASCII"
                    print(f"MSH {version} {mode} passed with a port and a heat flux.")
    finally:
        gmsh.finalize()


if __name__ == "__main__":
    main()
