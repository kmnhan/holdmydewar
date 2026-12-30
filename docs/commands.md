# Command and Python reference

[Install holdmydewar](../README.md#install-holdmydewar) in your Python environment. Run the examples from the directory that contains `examples/`. The [example library](../examples/README.md) gives a complete input file and a result for each calculation.

Use `holdmydewar --help` to list the commands. Use `holdmydewar --version` to check the installed version.

## Input and output

```text
holdmydewar COMMAND [FILE|-]
```

holdmydewar reads one JSON document. If you do not specify a file, holdmydewar reads standard input. You can also use `-` for standard input. holdmydewar writes the result to standard output and error messages to standard error.

These commands give the same result.

```sh
holdmydewar solve examples/conduction.json
holdmydewar solve - < examples/conduction.json
```

For a scene file, holdmydewar reads relative STL paths from the directory of that file. For standard input, it uses the current directory. In Python, use `base_dir` to select the directory.

## Commands

The Python functions accept dictionaries and lists with the same fields as the JSON input. The tables show calls with the required arguments. See each guide for the optional settings.

### Thermal networks

| Command | JSON input | Python function | Result |
|---|---|---|---|
| `solve` | Network | `solve(network)` | Temperatures and heat balance |
| `material` | `material`, `temperatures_k`, optional `reference_k` | `material(model, temperatures_k)` | Conductivity and its integral at each temperature |
| `transient` | `network`, `dt_s`, `steps` | `transient(network, dt_s, steps)` | One result per time step |

For `material`, the default reference temperature is the first value in `temperatures_k`. To change the reference temperature, specify `reference_k`.

### Parameter studies

| Command | JSON input | Python function | Result |
|---|---|---|---|
| `batch` | Array of networks | `batch(networks)` | Solutions in input order |
| `sweep` | `network`, `axes` | `sweep(network, axes)` | Nominal result and a solution or error for each case |
| `uncertainty` | `model`, `parameters`, `outputs`, `samples` | `uncertainty(study)` | Statistics, correlations, limit checks and failed cases |

Use `batch` for independent networks. If holdmydewar cannot solve a network, the batch stops without a result. Use `sweep` to change numeric inputs and keep each result or error. See [Thermal networks](physics.md).

Use [uncertainty analysis](uncertainty.md) when you have probability distributions for the inputs. Each sample uses the same calculation as the nominal model. Examine `failed` before you use the results.

### Solids and joints

| Command | JSON input | Python function | Result |
|---|---|---|---|
| `reduce` | Mesh | `reduce_mesh(mesh)` | Solid for a network, volume and error checks |
| `field` | `mesh`, `port_k`, optional `patch_w` | `field(mesh, port_k)` | Vertex temperatures and heat flux in each element |
| `surfaces` | Mesh | `surface_geometries(mesh)` | Triangles for each surface patch |
| `contacts` | `network`, `meshes`, `contacts` | `contacts(study)` | Local joint temperatures, heat flow and convergence |

See [Heat conduction in solids](mesh.md) for mesh inputs and field export. See [Thermal contacts](contacts.md) for joint properties and refinement.

### Radiation

| Command | JSON input | Python function | Result |
|---|---|---|---|
| `windows` | Scene for `trace` or `exchange` | `sampling_windows(scene)` | Position, size and source of each sampling window |
| `trace` | Scene with one probe | `trace(scene)` | Incident and net power at the probe |
| `exchange` | Scene with no probe | `exchange(scene)` | Heat exchange between each pair of nodes |
| `coupled` | Study with `network`, `meshes` and `radiation` | `coupled(study)` | Local temperatures, radiation and convergence |
| `coupled-batch` | `study`, `cases` | `coupled_batch(study, cases)` | One report per case in input order |

Use [radiation exchange](rays.md) for isothermal surfaces. For temperature gradients on a surface, use [local radiation](coupled.md).

## Exit codes

| Code | Meaning | Action |
|---:|---|---|
| 0 | The command completed. | For `sweep` and `uncertainty`, examine `failed` and `nominal`. |
| 1 | holdmydewar could not read the input or solve the model. | Use the error message to find the input or model condition to correct. |
| 2 | A contact or radiation study stopped before convergence. | Examine `stop_reason` and the last entry in `levels`. |

For exit code 2, standard output contains the report. For `coupled-batch`, it contains all reports. Examine `converged` for each case.

In Python, a solver error raises `hmd.ModelError`. If the study does not converge, Python raises `hmd.ContactConvergenceError` or `hmd.CoupledConvergenceError`. The exception includes `report`. For a batch, `index` identifies the first case without convergence and `reports` contains all cases.

## Change a model in Python

This example doubles the cross section of the bar. The larger area doubles the heat load from 4 W to 8 W.

```sh
python - <<'PY'
from copy import deepcopy
import json
from pathlib import Path

import holdmydewar as hmd

bar = json.loads(Path("examples/conduction.json").read_text())
wide = deepcopy(bar)
wide["links"][0]["law"]["geometry"]["area_m2"] *= 2
for result in hmd.batch([bar, wide]):
    print(f'Bath load = {result["nodes"]["bath"]["load_w"]:.3f} W')
PY
```

## Settings

| Variable | Function |
|---|---|
| `HOLDMYDEWAR_BIN` | Path to the executable for the Python interface. The default is the executable in the Python environment. |
| `RAYON_NUM_THREADS` | Number of worker threads for parallel calculations. |

For the Rust library reference, see [Development](validation.md#set-up-the-development-environment).
