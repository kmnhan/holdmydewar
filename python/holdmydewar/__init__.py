"""holdmydewar — I can get another kelvin out of this.

Calculate cryogenic heat loads and temperatures from Python.
The Python package includes the holdmydewar executable.
Use dictionaries and lists with the fields in docs/commands.md.
Use batch for independent networks or sweep to vary inputs in one network.
Use uncertainty to estimate the spread of results and check design limits.
"""

import csv
import json
import math
import os
import subprocess
from collections.abc import Iterable, Sequence
from functools import cache
from importlib.metadata import PackageNotFoundError, files
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
type Model = dict[str, Any]


class ModelError(ValueError):
    """holdmydewar could not read the model or complete the calculation."""


def _executable() -> Path:
    """Locate the solver even if the caller did not activate the environment."""
    if (override := os.environ.get("HOLDMYDEWAR_BIN")) is not None:
        path = Path(override).expanduser().resolve()
        if not path.is_file():
            raise FileNotFoundError(f"HOLDMYDEWAR_BIN does not identify a file: {path}")
        return path
    return _installed_executable()


@cache
def _installed_executable() -> Path:
    """Find the binary recorded by the installer, including user and target installs."""
    name = "holdmydewar.exe" if os.name == "nt" else "holdmydewar"
    try:
        entries = files("holdmydewar")
    except PackageNotFoundError:
        entries = None
    for entry in entries or ():
        if entry.name == name and entry.parent.name.lower() in {"bin", "scripts"}:
            installed = Path(entry.locate()).resolve()
            if installed.is_file():
                return installed
    # Source examples also work after a direct Cargo build.
    local = ROOT / "target" / "release" / name
    if (ROOT / "Cargo.toml").is_file() and local.is_file():
        return local
    raise FileNotFoundError(
        "Install the holdmydewar package, build the solver with 'cargo build --release --locked', "
        "or set HOLDMYDEWAR_BIN to the executable path."
    )


def _run(command: str, obj: Any, *, base_dir: Path | str | None = None) -> Any:
    binary = _executable()
    result = subprocess.run(
        [str(binary), command],
        input=json.dumps(obj, allow_nan=False),
        capture_output=True,
        encoding="utf-8",
        cwd=base_dir,
        check=False,
    )
    # Preserve the complete report on spatial and optical budget stops.
    if (
        command in ("contacts", "coupled", "coupled-batch")
        and result.returncode == 2
        and result.stdout
    ):
        report = json.loads(result.stdout)
        rows = report if command == "coupled-batch" else [report]
        if any(row.get("converged") is False for row in rows):
            return report
    if result.returncode:
        raise ModelError(
            result.stderr.strip() or f"solver exited with {result.returncode}"
        )
    return json.loads(result.stdout)


def solve(network: Model) -> Model:
    """Return steady temperatures and the heat balance for each node."""
    return _run("solve", network)


def load_map(
    nodes: Sequence[str],
    rows: Iterable[Sequence[float | str]],
    *,
    initial_w: Sequence[float] | None = None,
) -> Model:
    """Create a two-stage load map from rows of (Q1, Q2, T1, T2).

    Specify both loads in W and both temperatures in K. Include each load
    pair once. Use the same stage order for nodes, rows and initial_w.
    """
    if (
        isinstance(nodes, str)
        or len(nodes) != 2
        or nodes[0] == nodes[1]
        or not all(isinstance(n, str) and n.strip() for n in nodes)
    ):
        raise ValueError("specify two distinct stage names in order")
    data = {}
    for number, row in enumerate(rows, 1):
        try:
            a, b, t, u = map(float, row)
        except (ValueError, TypeError) as error:
            raise ValueError(
                f"row {number} must have four numbers in W, W, K, K"
            ) from error
        if not all(math.isfinite(v) and v >= 0 for v in (a, b, t, u)):
            raise ValueError(
                f"row {number} requires nonnegative finite powers and temperatures"
            )
        if (a, b) in data:
            raise ValueError(f"duplicate point at ({a}, {b}) W")
        data[a, b] = [t, u]
    first = sorted({a for a, b in data})
    second = sorted({b for a, b in data})
    if min(len(first), len(second)) < 2:
        raise ValueError("need at least two loads on each axis")
    if len(data) != len(first) * len(second):
        missing = next((a, b) for a in first for b in second if (a, b) not in data)
        raise ValueError(f"incomplete load grid, missing {missing} W")
    result = dict(
        nodes=list(nodes),
        first_w=first,
        second_w=second,
        temperature_k=[[data[a, b] for b in second] for a in first],
    )
    if initial_w is not None:
        if len(initial_w) != 2 or not all(
            axis[0] <= value <= axis[-1]
            for value, axis in zip(initial_w, (first, second), strict=True)
        ):
            raise ValueError("initial_w must contain two loads within the grid")
        result["initial_w"] = list(map(float, initial_w))
    return result


def load_map_csv(
    path: Path | str,
    nodes: Sequence[str],
    *,
    initial_w: Sequence[float] | None = None,
) -> Model:
    """Read a load map from CSV columns first_w,second_w,first_k,second_k."""
    with Path(path).open(newline="", encoding="utf-8-sig") as stream:
        table = csv.reader(stream)
        if next(table, None) != ["first_w", "second_w", "first_k", "second_k"]:
            raise ValueError("expected CSV columns first_w,second_w,first_k,second_k")
        return load_map(nodes, table, initial_w=initial_w)


def material(
    model: Model, temperatures_k: list[float], *, reference_k: float | None = None
) -> list[Model]:
    """Return conductivity in W/(m K) and its signed integral in W/m.

    The default reference_k is the first entry in temperatures_k.
    """
    return _run(
        "material",
        dict(material=model, temperatures_k=temperatures_k, reference_k=reference_k),
    )


def batch(networks: list[Model]) -> list[Model]:
    """Solve independent networks in parallel. Return results in input order."""
    return _run("batch", networks)


def sweep(network: Model, axes: list[Model]) -> Model:
    """Return the nominal result and a solution or error for each case.

    Each axis has a name, path and values. A path selects a list item by
    name or zero-based index. The last axis changes fastest.
    """
    return _run("sweep", dict(network=network, axes=axes))


def uncertainty(study: Model, *, base_dir: Path | str | None = None) -> Model:
    """Calculate statistics for the selected model results.

    Supply model, parameters, outputs and samples. Each path starts at the
    input or result of the selected command. Check failed and nominal before
    you use the statistics. For relative STL paths, set base_dir.
    """
    return _run("uncertainty", study, base_dir=base_dir)


def transient(network: Model, dt_s: float, steps: int, **options) -> list[Model]:
    """Return temperatures and heat balances at the end of each time step."""
    return _run(
        "transient",
        dict(network=network, dt_s=dt_s, steps=steps, options=options or None),
    )


def sampling_windows(
    scene: Model, *, base_dir: Path | str | None = None
) -> list[Model]:
    """List sampling windows in a trace or exchange scene.

    Each entry gives the window location, area and source. A window can
    contain an obstruction. Use trace or exchange to calculate visibility.
    """
    return _run("windows", scene, base_dir=base_dir)


def trace(scene: Model, *, base_dir: Path | str | None = None) -> Model:
    """Calculate the incident power and net heat load on one receiver.

    The result includes radiation links for a network. For relative STL
    paths, set base_dir to the scene directory. If a source gives zero
    power, examine unseen_net_upper_95_w.
    """
    return _run("trace", scene, base_dir=base_dir)


def exchange(scene: Model, *, base_dir: Path | str | None = None) -> Model:
    """Return net radiation loads and links between isothermal nodes.

    For a pair without a link, examine unseen_area_upper_95_m2.
    """
    return _run("exchange", scene, base_dir=base_dir)


def reduce_mesh(mesh: Model) -> Model:
    """Return a solid for a thermal network and the mesh quality checks."""
    return _run("reduce", mesh)


class ContactConvergenceError(ModelError):
    """Mesh refinement stopped before convergence. See the report attribute."""

    def __init__(self, report: Model):
        self.report = report
        super().__init__(
            f"Contact refinement stopped at {report['stop_reason']} after "
            f"{len(report['levels'])} levels. Examine the last change in "
            "exception.report['levels']. Refine the initial mesh or increase the limit."
        )


def contacts(study: Model, *, require_converged: bool = True) -> Model:
    """Calculate joint heat flow and local temperatures with mesh refinement.

    Set options.include_fields to keep the final mesh for write_vtk.
    If the mesh does not converge, contacts raises ContactConvergenceError.
    Set require_converged=False to get the report without an exception.
    """
    report = _run("contacts", study)
    if require_converged and not report["converged"]:
        raise ContactConvergenceError(report)
    return report


class CoupledConvergenceError(ModelError):
    """A mesh or radiation check failed. See the report attribute."""

    def __init__(
        self, report: Model, *, index: int = 0, reports: list[Model] | None = None
    ):
        self.report = report
        self.index = index
        self.reports = [report] if reports is None else reports
        super().__init__(
            f"Coupled study stopped at {report['stop_reason']}. "
            f"{report['radiation']['diagnostic']}"
        )


def coupled(
    study: Model, *, require_converged: bool = True, base_dir: Path | str | None = None
) -> Model:
    """Calculate radiation at local surface temperatures and solve the heat balance.

    Set options.include_fields for temperatures and triangle heat fluxes.
    If a convergence check fails, examine CoupledConvergenceError.report.
    Set require_converged=False to get the report without an exception.
    """
    report = _run("coupled", study, base_dir=base_dir)
    if require_converged and not report["converged"]:
        raise CoupledConvergenceError(report)
    return report


def coupled_batch(
    study: Model,
    cases: Iterable[Model],
    *,
    require_converged: bool = True,
    base_dir: Path | str | None = None,
) -> list[Model]:
    """Compare thermal cases with the same geometry and surface finishes.

    Each case starts with the original study. A case can replace the network
    or change the materials of specified parts. If a case fails a convergence
    check, the exception gives its index and all reports in input order.
    """
    reports = _run(
        "coupled-batch", {"study": study, "cases": list(cases)}, base_dir=base_dir
    )
    if require_converged:
        for index, report in enumerate(reports):
            if not report["converged"]:
                raise CoupledConvergenceError(report, index=index, reports=reports)
    return reports


def surface_geometries(mesh: Model) -> dict[str, Model]:
    """Return the outward-facing triangles of each named surface patch."""
    return _run("surfaces", mesh)


def field(
    mesh: Model,
    port_k: dict[str, float],
    *,
    patch_w: dict[str, float] | None = None,
) -> Model:
    """Calculate vertex temperatures and the heat flux in each element.

    Specify all terminal temperatures or the clamp temperatures and patch
    powers. Positive power enters the solid. For a mesh without clamps,
    specify the temperature of the first patch and all other patch powers.
    """
    return _run("field", dict(mesh=mesh, port_k=port_k, patch_w=patch_w))


def field_from_solution(mesh: Model, solution: Model) -> Model:
    """Calculate a temperature field from the network solution.

    Use the same geometry, terminal order, name and material as for reduction.
    """
    clamps = [p["node"] for p in mesh.get("ports", [])]
    terminals = clamps + [p["node"] for p in mesh.get("patches", [])]
    if len(terminals) < 2:
        raise ModelError("need at least two terminals")
    ref = terminals[0]
    given = len(clamps) or 1
    try:
        temps = {n: solution["nodes"][n]["temperature_k"] for n in terminals}
        watts = {}
        for i, n in enumerate(terminals[1:]):
            name = f"{mesh['name']}[{i}]"
            flow = solution["links"][name]
            if (flow["from"], flow["to"]) != (n, ref):
                raise ModelError(f"terminal order differs for {name}")
            watts[n] = flow["heat_w"]
    except KeyError as exc:
        raise ModelError(f"missing mesh or solution entry {exc}") from exc
    watts[ref] = -math.fsum(watts.values())
    result = field(
        mesh,
        {n: temps[n] for n in terminals[:given]},
        patch_w={n: watts[n] for n in terminals[given:]},
    )
    tolerance = 1e-6 * max(map(abs, watts.values())) + 1e-12
    for n, q in result["port_heat_w"].items():
        if abs(q - watts[n]) > tolerance:
            raise ModelError(
                f"Heat flow mismatch at {n}. Examine the mesh and material."
            )
    for n, t in result.get("patch_k", {}).items():
        if not math.isclose(t, temps[n], rel_tol=1e-6, abs_tol=1e-8):
            raise ModelError(
                f"Temperature mismatch at {n}. Examine the mesh and material."
            )
    return result


def write_vtk(path: Path | str, mesh: Model, result: Model) -> None:
    """Save the temperature and heat flux fields on the final mesh in VTK format."""
    points = mesh["vertices_m"]
    cells = mesh["tetrahedra"]
    t = result["temperature_k"]
    q = result["heat_flux_w_m2"]
    if len(points) != len(t) or len(cells) != len(q):
        raise ValueError("field and mesh sizes differ")
    with Path(path).open("w", encoding="ascii", newline="\n") as out:

        def line(*args):
            print(*args, file=out)

        line("# vtk DataFile Version 3.0")
        line("holdmydewar thermal field in SI")
        line("ASCII")
        line("DATASET UNSTRUCTURED_GRID")
        line("POINTS", len(points), "double")
        for point in points:
            line(*point)
        line("CELLS", len(cells), 5 * len(cells))
        for tet in cells:
            line(4, *tet)
        line("CELL_TYPES", len(cells))
        for _ in cells:
            line(10)
        line("POINT_DATA", len(points))
        line("SCALARS temperature_k double 1")
        line("LOOKUP_TABLE default")
        for value in t:
            line(value)
        line("CELL_DATA", len(cells))
        line("VECTORS heat_flux_w_m2 double")
        for vector in q:
            line(*vector)


def write_radiation_vtk(path: Path | str, report: Model, mesh: str, patch: str) -> None:
    """Save the surface temperature in K and radiation flux in W/m² in VTK format.

    Set options.include_fields before the calculation. A positive flux enters
    the solid. The file includes temperature errors and bias estimates when
    available.
    """
    fields = report.get("fields", {})
    if mesh not in fields:
        raise ValueError("select a solved mesh and enable options.include_fields")
    field = fields[mesh]
    body = field["mesh"]
    faces = next(
        (
            p["triangles"]
            for p in body["patches"]
            if p["node"] == patch and p["kind"] == "surface"
        ),
        None,
    )
    surface = report["radiation"]["surfaces"].get(f"{mesh}.{patch}")
    if not faces or not surface:
        raise ValueError(f"no radiating boundary {mesh}.{patch}")
    flux = surface.get("flux_w_m2", [])
    if len(faces) != len(flux):
        raise ValueError(
            "boundary and flux sizes differ. Enable options.include_fields"
        )
    vertices = sorted({i for face in faces for i in face})
    ids = {i: j for j, i in enumerate(vertices)}
    with Path(path).open("w", encoding="ascii", newline="\n") as out:

        def line(*args):
            print(*args, file=out)

        line("# vtk DataFile Version 3.0")
        line("holdmydewar radiation into the solid in SI")
        line("ASCII")
        line("DATASET POLYDATA")
        line("POINTS", len(vertices), "double")
        for i in vertices:
            line(*body["vertices_m"][i])
        line("POLYGONS", len(faces), 4 * len(faces))
        for tri in faces:
            line(3, *(ids[i] for i in tri))
        line("POINT_DATA", len(vertices))
        line("SCALARS temperature_k double 1")
        line("LOOKUP_TABLE default")
        for i in vertices:
            line(field["temperature_k"][i])
        sampling = report["radiation"]["sampling"]
        for stat in ("se_k", "bias_k"):
            values = sampling.get(f"field_{stat}", {}).get(mesh)
            if values is not None:
                line(f"SCALARS temperature_{stat} double 1")
                line("LOOKUP_TABLE default")
                for i in vertices:
                    line(values[i])
        line("CELL_DATA", len(faces))
        line("SCALARS net_radiation_w_m2 double 1")
        line("LOOKUP_TABLE default")
        for q in flux:
            line(q)
