# Uncertainty analysis

Use `uncertainty` to estimate the spread of temperatures and heat loads. Specify a probability distribution for each uncertain input. holdmydewar calculates the nominal result and a set of samples. Each sample uses one combination of input values.

For a list of specified values with no probabilities, use a [parameter sweep](physics.md#ranges-for-uncertain-inputs).

## Check a sensor temperature limit

The [two-stage model](../examples/base_temperatures.json) has a nominal sensor temperature of 2.8900 K. The [Python example](../python/temperature_limits.py) uses a limit of 3.2 K. The input distributions are assumptions for this example.

| Input | Distribution | Values |
|---|---|---|
| Shield emissivity | Uniform | 0.05 to 0.25 |
| Heat input to the cold plate | Triangular | Minimum 5 mW, mode 25 mW, maximum 100 mW |
| Conductance of the cold link | Log-uniform | 0.08 to 0.5 W/K |
| Conductance of the sensor mount | Lognormal | Median 0.015 W/K, standard deviation of the natural logarithm ln(1.5) |

1. [Install holdmydewar](../README.md#install-holdmydewar).
2. Run the example from the directory that contains `examples/`.

   ```sh
   python python/temperature_limits.py
   ```

3. Verify that all 16,384 cases have a solution.
4. Compare the sensor results with the table.

   | Quantity | Result |
   |---|---:|
   | Mean temperature | 3.1067 K |
   | Standard deviation of temperature | 0.2696 K |
   | Standard error of the mean | 0.000376 K |
   | 5th and 95th percentiles | 2.7582 K and 3.6343 K |
   | Fraction at or below 3.2 K | 69.82% |
   | Standard error of this fraction | 0.17 percentage points |

5. Repeat the study with more samples and a different seed.

   ```sh
   python python/temperature_limits.py --samples 65536 --seed 97
   ```

6. Compare the change in the result with your design margin.

The second calculation gives a mean of 3.1065 K and a fraction of 69.65%. More samples decrease the sampling error. The temperature spread depends on the input distributions.

The rank correlation with sensor temperature is +0.689 for plate power and −0.577 for cold link conductance. Higher plate power tends to increase the sensor temperature. Higher conductance tends to decrease it.

## Prepare a study

The [heater example](../examples/uncertainty.json) connects a heater to a 4 K bath. A conductance of 0.1 W/K gives a heater temperature of 5 K to 7 K for the specified power range.

1. Make a copy of `examples/uncertainty.json`.

   ```sh
   mkdir -p results
   cp examples/uncertainty.json results/study.json
   ```

2. Run the reference calculation.

   ```sh
   holdmydewar uncertainty results/study.json
   ```

3. Verify that `outputs.heater_k.mean` is 6.000 K to three decimal places.
4. Verify that `joint_limits.within` is 6,144 of 8,192 samples.
5. In `model`, specify one command and its input.
6. In `parameters`, specify a name, a path and a distribution for each uncertain input.
7. In `outputs`, specify a name and a path for each numeric result.
8. If a result has a limit, add `lower` or `upper` in the units of that result.
9. Run the calculation again.

   ```sh
   holdmydewar uncertainty results/study.json
   ```

10. Examine `nominal` and `failed` before you use the statistics.

An input path starts at the input to the selected command. A result path starts at its report. Use a field name, a unique `name` in an array, or a zero-based array index. For a transient, the first result index is the first time step.

| Key in `model` | Example input path | Example result path |
|---|---|---|
| [`solve`](../examples/base_temperatures.json) | `["links", "intercepted leads", "law", "w_per_k"]` | `["nodes", "second", "load_w"]` |
| [`transient`](../examples/cooldown.json) | `["network", "nodes", "block", "power_w"]` | `[29, "nodes", "block", "temperature_k"]` |
| [`material`](../examples/material.json) | `["temperatures_k", 1]` | `[1, "integral_w_m"]` |
| [`reduce`](../examples/bar.json) | `["vertices_m", 1, 0]` | `["solid", "shape_m", 0, 0]` |
| [`field`](../examples/bar_field.json) | `["patch_w", "heater"]` | `["patch_mean_k", "heater"]` |
| [`contacts`](../examples/contacts.json) | `["contacts", "joint", "h_w_m2k"]` | `["parts", "bar", "maximum_k"]` |
| [`trace`](../examples/aperture.json) | `["probe", "absorptance"]` | `["net_absorbed_w"]` |
| [`exchange`](../examples/shells.json) | `["surfaces", 0, "emissivity"]` | `["net_absorbed_w", "mass"]` |
| [`coupled`](../examples/coupled.json) | `["radiation", "surfaces", 0, "emissivity"]` | `["radiation", "part_balances", "bar", "radiation_w"]` |

Use the [command reference](commands.md) for relative STL paths. A positive link heat flow goes from `from` to `to`. A positive heat load supplies heat to a part.

## Select a distribution

Set `distribution.kind` for each parameter. Use the units of the target field for values, limits and standard deviations. A scale factor has no units.

| `kind` | Fields | Application |
|---|---|---|
| `uniform` | `min`, `max` | Equal probability for intervals of equal width |
| `log_uniform` | Positive `min` and `max` | Equal probability for equal ratios of the interval limits |
| `triangular` | `min`, `mode`, `max` | A bounded input with a most probable value |
| `normal` | `mean`, `std_dev` | Symmetric variation with no fixed limits |
| `lognormal` | `median`, `log_std_dev` | A positive input with a specified standard deviation of its natural logarithm |
| `discrete` | `values`, optional `weights` | Measured values or a finite set of choices |

The maximum must exceed the minimum. The mode must be in that interval. Specify positive standard deviations and a positive lognormal median. For `discrete`, use one nonnegative weight per value with a positive total. Without weights, each entry has the same probability.

For an integer field, use `discrete` with integer values. For a bounded physical quantity such as emissivity, select a distribution within its limits. holdmydewar counts invalid model inputs as failed samples. It does not replace these draws.

## Change several inputs together

The default `mode` is `set`. This mode replaces the target value with the draw. Use `scale` to multiply the original value by the draw. Use `offset` to add the draw to the original value.

Use `also` for additional paths that must use the same draw. For example, the following parameter specifies a common calibration factor for three conductivity values. The first column of each table row contains the temperature. The second column contains the conductivity.

```json
{
  "name": "calibration",
  "mode": "scale",
  "path": ["material", "points", 0, 1],
  "also": [["material", "points", 1, 1], ["material", "points", 2, 1]],
  "distribution": {"kind": "uniform", "min": 0.95, "max": 1.05}
}
```

Use each target field only once. For a change in a dimension, include all coordinates that define the moving face.

For a wire with several thermal intercepts, a common scale factor can change the conductance of all wire segments. Each joint can have a separate conductance distribution. See the [two-intercept check](uncertainty-validation.md#wire-with-two-thermal-intercepts).

### Specify correlated inputs

Separate parameters are independent by default. For partial correlation, add `gaussian_copula` to the study. A Gaussian copula uses correlated normal variables to generate the specified input distributions.

In the [heater example](../examples/uncertainty.json), replace `parameters` and add `gaussian_copula` with these values.

```json
{
  "parameters": [
    {
      "name": "bath_k",
      "path": ["nodes", "bath", "fixed_k"],
      "distribution": {"kind": "normal", "mean": 4, "std_dev": 0.2}
    },
    {
      "name": "power_w",
      "path": ["nodes", "heater", "power_w"],
      "distribution": {"kind": "normal", "mean": 0.2, "std_dev": 0.02}
    }
  ],
  "gaussian_copula": {
    "parameters": ["bath_k", "power_w"],
    "correlation": [[1, -0.5], [-0.5, 1]]
  }
}
```

The calculated standard deviation of heater temperature is 0.201 K. The analytical result is 0.200 K.

The row and column order follows `gaussian_copula.parameters`. Specify a symmetric positive definite matrix with ones on the diagonal. The matrix applies to the normal variables. For other distributions, the linear correlations of the physical inputs can differ. See [Correlation checks](uncertainty-validation.md#correlated-inputs).

## Sample a contact coefficient

This calculation uses the [bar with one joint](../examples/contacts.json). The joint coefficient varies from 100 to 400 W/(m² K). The heater supplies 0.4 W. The bath stays at 4 K.

```sh
python - <<'PY'
import json
from pathlib import Path
import holdmydewar as hmd

model = json.loads(Path("examples/contacts.json").read_text())
study = {
    "model": {"contacts": model},
    "parameters": [{
        "name": "h",
        "path": ["contacts", "joint", "h_w_m2k"],
        "distribution": {"kind": "log_uniform", "min": 100, "max": 400},
    }],
    "outputs": [{
        "name": "heater_k",
        "path": ["solution", "nodes", "heater", "temperature_k"],
        "upper": 10,
    }],
    "samples": 2048,
    "replicates": 8,
    "seed": 42,
}
report = hmd.uncertainty(study)
if report["failed"] or "error" in report["nominal"]:
    raise SystemExit((report["nominal"], report["failures"]))
t = report["outputs"]["heater_k"]
print(f"Mean heater temperature = {t['mean']:.3f} K")
print(f"Fraction at or below 10 K = {t['limits']['fraction_within']:.1%}")
PY
```

The bar adds 4 K to the joint temperature. The mean heater temperature is 10.164 K. Half of the samples meet the limit.

## Select the sample count

| Study field | Default | Function |
|---|---|---|
| `samples` | Required | Total number of samples, excluding the nominal calculation |
| `method` | `latin_hypercube` | Sampling method. The alternative is `monte_carlo`. |
| `replicates` | `1` | Number of independent groups of equal size. This number must divide `samples`. |
| `seed` | `0` | Nonnegative integer for the input draws |
| `quantiles` | `[0.05, 0.5, 0.95]` | Probabilities for the requested percentiles, in order |
| `include_samples` | `false` | Set to `true` for the inputs and results or error of each sample. |

Latin hypercube sampling divides each independent input distribution into intervals of equal probability. Each group has one draw per interval. For correlated inputs, this division occurs before the correlation transform. Monte Carlo sampling uses independent draws for each case.

Use two or more groups to estimate the standard error with Latin hypercube sampling. Increase the sample count until the results agree within the required accuracy. Check the percentiles and limit fractions separately from the mean.

For radiation calculations, the study seed controls the input draws. The scene seed controls the ray histories. To check ray sampling error, increase the ray count or repeat the calculation with a different scene seed.

## Interpret the report

`nominal.outputs` contains the selected results for the original model. The statistics in `outputs` use only samples with a solution for every selected result. The nominal calculation stays separate.

| Field for one result | Meaning |
|---|---|
| `mean`, `std_dev` | Sample mean and sample standard deviation, in the units of the result |
| `mean_se` | Standard error of the estimated mean, in the same units |
| `quantiles` | Probability and value for each requested percentile |
| `min`, `max` | Observed value, zero-based sample index and parameter draws |
| `correlations` | Pearson linear correlation and Spearman rank correlation with each parameter |
| `limits.within` | Number of samples between the inclusive limits |
| `limits.fraction_within` | Fraction of solved samples that meet the limits |
| `limits.fraction_se` | Standard error of the estimated fraction |
| `limits.fraction_range` | Fraction of all samples if none or all of the failed cases meet the limits |

`joint_limits` checks all limits in the same sample. The range in `fraction_range` accounts only for failed cases. If you observe no violations, use more samples before you assess a small probability of failure.

A positive rank correlation indicates that higher input values tend to give higher results. A small correlation can occur when a response changes direction. For a constant input or result, the correlation is `null`.

With only one solution, `std_dev` is `null`. If any case fails or a Latin hypercube study has only one group, the standard errors are `null`. With no solutions, `outputs` is empty.

### Correct a failed study

1. If `nominal.error` is present, run the selected command on the original model.
2. If `failed` exceeds zero, examine the inputs and messages in `failures`.
3. For a material or cooler range error, compare the sampled values with the data limits.
4. For a convergence error, check the [contact](contacts.md#mesh-convergence) or [radiation](coupled.md) settings.
5. To examine more than eight failures, set `include_samples` to `true`.
6. After you correct the model, repeat the study with the same seed.

See [Uncertainty verification](uncertainty-validation.md) for analytical results, sampling checks and run times.
