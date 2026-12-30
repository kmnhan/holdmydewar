# Terminology for cryostat models

Use the term for the physical quantity or method in the text. Keep the exact software identifier in code formatting.

| Concept | Use in the guides | Examples in the literature |
|---|---|---|
| Thermal network | A node has one temperature. A link describes heat transfer between two nodes. | [Cryogenic thermal networks](https://doi.org/10.1109/TEC.2025.3558014) and [thermal design of a cryostat](https://doi.org/10.1088/1361-6668/ac64cc) |
| Heat load and cooling power | A heat load supplies power to a part. Cooling power gives the rate at which a cryocooler can remove heat. | [Two-stage cryocooler](https://doi.org/10.1088/1361-6668/ac64cc) and [pulse tube cryocooler](https://www.sciencedirect.com/science/article/pii/S0011227524001966) |
| Thermal contact resistance | Give the temperature difference across a joint per unit heat flow in K/W. | [Contact resistance measurements](https://www.sciencedirect.com/science/article/pii/S0011227524001425) and [copper contacts at low temperatures](https://www.sciencedirect.com/science/article/pii/S0011227519300943) |
| Finite element analysis | A mesh divides a solid into elements for calculation of the temperature distribution. | [Conduction cooling of a coil](https://doi.org/10.1016/j.cryogenics.2022.103563) and [radiation shield analysis](https://www.sciencedirect.com/science/article/abs/pii/S0920379611000299) |

Use `sensor` for the example component. A temperature sensor measures temperature. Specify the measured quantity only when the model identifies it. See [instrumentation of a cryostat](https://doi.org/10.1016/j.nima.2011.07.039).

For example, `load_maps` specifies the stage temperatures at known heat loads. The name of the field describes the file format. The temperatures and loads describe the performance of the cryocooler.
