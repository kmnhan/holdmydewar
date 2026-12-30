# holdmydewar

*“I can get another kelvin out of this.”*

holdmydewar calculates heat loads, temperatures and cooldown times in a cryostat. Start with the part that must stay cold. Follow the heat from that part to the cryocooler.

## Install holdmydewar

Use Python 3.12 or later. The package includes the Python interface and the `holdmydewar` command.

| Environment | Command |
|---|---|
| uv project | `uv add holdmydewar` |
| Active virtual environment with uv | `uv pip install holdmydewar` |
| Active virtual environment with pip | `python -m pip install holdmydewar` |

## Compare two sensor mounts

A sensor dissipates 3 mW. Its mount conducts the heat to a plate at 2.7 K. Which mount keeps the sensor below **3.2 K**?

Each **node** represents a part at one temperature. A **link** describes how heat flows between two nodes. Together, the nodes and links form a **thermal network**.

In this example, the sensor and plate are the nodes. The mount is the link. Its **thermal conductance** gives the heat flow per kelvin of temperature difference.

The solver uses `initial_k` as the first estimate of the sensor temperature. The value of `fixed_k` holds the plate at 2.7 K.

In a uv project, start Python with `uv run python`.

```python
import holdmydewar as hmd

mount = {"kind": "conductance", "w_per_k": 0.015}
model = {
    "nodes": [
        {"name": "sensor", "initial_k": 3.0, "power_w": 0.003},
        {"name": "plate", "fixed_k": 2.7},
    ],
    "links": [
        {"name": "mount", "from": "sensor", "to": "plate", "law": mount},
    ],
}

for conductance in (0.015, 0.005):
    mount["w_per_k"] = conductance
    result = hmd.solve(model)
    temperature = result["nodes"]["sensor"]["temperature_k"]
    print(f"{conductance * 1000:.0f} mW/K   {temperature:.3f} K")
```

| Mount conductance | Sensor temperature | Below 3.2 K |
|---:|---:|:---:|
| 15 mW/K | 2.900 K | Yes |
| 5 mW/K | 3.300 K | No |

At steady state, the heat that leaves the sensor equals the power it dissipates. For the first mount, the temperature rise is 3 mW ÷ 15 mW/K = 0.2 K. The sensor temperature is 2.7 K + 0.2 K = **2.9 K**.

## Predict the plate temperature

In the first calculation, you specified the plate temperature. In a cryostat, the heat load also affects the temperature of the plate.

The [two-stage example](examples/base_temperatures.json) includes a radiation shield, a cold plate and a sensor. The first stage of the cryocooler cools the shield. The second stage cools the plate.

```text
Electrical power ──┐          mount             thermal link
                   ├──► Sensor ────► Cold plate ───────────► Second stage
Thermal radiation ─┘
```

The plate also receives heat from wires and radiation from the shield. A change in the load on one stage can affect both stage temperatures.

A **load map** gives both stage temperatures for each pair of applied heat loads. The solver calculates the heat balance of the stages and the connected parts together. For your design, [enter the load map for your cryocooler](docs/physics.md#stage-temperatures-from-applied-loads).

### Run the two-stage example

The [source archive](https://pypi.org/project/holdmydewar/#files) and this repository contain the [example files](examples/README.md). If you use a separate uv project, activate its environment first. Run the commands from the directory that contains `examples/`.

1. Calculate the temperatures with the sample load map.

   ```sh
   holdmydewar solve examples/base_temperatures.json
   ```

2. Compare the results with the table.

   | Result field | Calculated value |
   |---|---:|
   | `nodes.first.temperature_k` | 25.840 K |
   | `nodes.shield.temperature_k` | 31.158 K |
   | `nodes.second.temperature_k` | 2.517 K |
   | `nodes.plate.temperature_k` | 2.679 K |
   | `nodes.sensor.temperature_k` | **2.890 K** |
   | `links.mount.heat_w` | +0.003172 W |

   The sensor dissipates 3.000 mW and absorbs 0.172 mW through an aperture. Positive heat flow in `links.mount.heat_w` goes from the sensor to the plate.

3. Change `w_per_k` in the `mount` link from `0.015` to `0.005`.
4. Run the calculation again.

The sensor temperature increases to **3.313 K**. The second stage temperature changes by less than 0.001 K. A measurement at the second stage alone cannot show whether the sensor meets the limit.

## Choose how much detail to include

Use one temperature for each part if the temperature differences within the part have little effect on your decision.

For example, a shield can be warmer near an aperture than at its mount. To calculate the temperature distribution, divide the shield into small elements. These elements form a **finite element mesh**. You can use a mesh for the shield and keep one temperature for each of the other parts.

## Use a STEP model

You can use the geometry of a STEP component to calculate its temperature distribution and heat flux. [Gmsh](https://gmsh.info/doc/texinfo/gmsh.html#t20) reads the STEP file and divides the solid into tetrahedra. The [mesh importer](docs/mesh.md#convert-a-gmsh-mesh) converts the mesh and its named surfaces to solver input.

For a uv project, install the importer with `uv add 'holdmydewar[mesh]'`.

1. [Create a mesh in Gmsh](docs/mesh.md#import-a-step-component) for each part that has one material.
2. Export each mesh as a `.msh` file.
3. Specify the material and the surfaces that connect to other parts.
4. Use [thermal contacts](docs/contacts.md) to specify how heat crosses each joint.

A **mesh node** is a point in the solid. A **thermal network node** represents a part or a surface at one temperature. For example, all mesh nodes on the cold end of a bar can share one bath temperature.

Try the [bar example](docs/mesh.md#convert-a-gmsh-mesh) with the supplied mesh. The [STEP verification](docs/validation.md#step-import) also runs without a design file.

## Check the model

| Check | What to compare |
|---|---|
| [Heat balance](docs/physics.md#convergence-criteria) | Compare the power imbalance at each node with the smallest heat load that matters to the design. |
| [Uncertainty in the inputs](docs/uncertainty.md) | Compare the range of sensor temperatures with the 3.2 K limit. |
| [Position of a heat source](docs/coupled.md#move-an-aperture) | Move the aperture along a strip. The mean temperature at the tip increases by 0.376 K with less than 0.00001 mW change in total heat load. |
| [Analytical solution](examples/conduction.json) | Run `holdmydewar solve examples/conduction.json`. The bar conducts 0.1 W/K × (44 K − 4 K) = 4 W. |

## Select a calculation

| Design question | Guide |
|---|---|
| What heat load must each stage remove? | [Thermal networks](docs/physics.md) |
| How long does the cooldown take? | [Transient heat transfer](docs/physics.md#transients) |
| Which combination of inputs gives the highest temperature? | [Parameter studies](docs/physics.md#ranges-for-uncertain-inputs) |
| How often does the design meet a temperature limit? | [Uncertainty analysis](docs/uncertainty.md) |
| Where is the warmest point in a part? | [Heat conduction in solids](docs/mesh.md) |
| What is the temperature drop across a joint? | [Thermal contacts](docs/contacts.md) |
| How much radiation enters through an opening? | [Radiation exchange](docs/rays.md) |
| How does radiation affect the temperature distribution? | [Radiation and surface temperature](docs/coupled.md) |

[Example library](examples/README.md) · [Command and Python reference](docs/commands.md) · [Verification](docs/validation.md)

## License

holdmydewar is licensed under the [Apache License 2.0](https://github.com/kmnhan/holdmydewar/blob/main/LICENSE).

The default Rust build and the Python wheels include [Intel Embree 4.5.0](https://github.com/RenderKit/embree/tree/v4.5.0) for ray tracing on triangle meshes.
Each wheel contains the [Embree license](https://github.com/RenderKit/embree/blob/v4.5.0/LICENSE.txt) and [third-party notices](https://github.com/RenderKit/embree/blob/v4.5.0/third-party-programs.txt) in `holdmydewar/licenses/embree/`.
