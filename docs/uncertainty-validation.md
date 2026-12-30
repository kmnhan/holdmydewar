# Uncertainty verification

These checks compare [uncertainty analysis](uncertainty.md) with analytical heat balances and probability distributions. All inputs are synthetic.

## Run the checks

Use the [development environment](validation.md#set-up-the-development-environment). Run these commands from the repository root.

```sh
cargo test --locked --test analytical
cargo test --locked --test uncertainty --test coupled
uv run --locked python -m unittest discover -s python -p test_uncertainty.py
uv run --locked python scripts/check_uncertainty.py
```

The [Rust tests](../tests/uncertainty.rs) check individual solutions and sample statistics. The [Python tests](../python/test_uncertainty.py) calculate independent statistics from the input draws. They also check all nine calculation types.

The [analytical checks](../scripts/check_uncertainty.py) use 65,536 samples for each heat balance below. The tables give absolute tolerances. The script compares values before rounding.

## Heated part and thermal joint

A heater supplies Q = 0.2 W to a joint with area A = 0.001 m². The bath temperature is 4 K. The joint coefficient h has a log-uniform distribution from 50 to 200 W/(m² K).

The temperature rise X = Q/(Ah) has a log-uniform distribution from 1 to 4 K. The mean of X is 3/ln(4) K. The mean of X² is 15/(2 ln(4)) K². The heater temperature at probability p is (4 + 4ᵖ) K.

| Heater result | Analytical | Calculated | Tolerance |
|---|---:|---:|---:|
| Mean (K) | 6.1640426 | 6.1640429 | 0.000005 |
| Standard deviation (K) | 0.8526583 | 0.8526647 | 0.00002 |
| 95th percentile (K) | 7.7321320 | 7.7319771 | 0.001 |
| Fraction at or below 6.5 K | 0.660964 | 0.660980 | 0.000123 |

The [heater example](../examples/uncertainty.json) holds the conductance constant and varies power from 0.1 to 0.3 W. The analytical mean temperature is 6 K. The calculation gives 5.9999969 K. Exactly 6,144 of 8,192 samples meet the 6.5 K limit.

## Conducting rod

The [rod](../examples/conduction.json) has a temperature gradient of 400 K/m. The cross section A has a triangular distribution. The minimum, mode and maximum are 0.0005, 0.001 and 0.002 m². Conductivity k has a lognormal distribution with median 10 W/(m K). The standard deviation of ln(k) is 0.2.

The heat flow is Q = kA ΔT/L. Independence gives E[kA] = E[k] E[A] and E[(kA)²] = E[k²] E[A²]. Here E denotes the mean over the input distributions.

| Heat flow | Analytical | Calculated | Tolerance |
|---|---:|---:|---:|
| Mean (W) | 4.760940 | 4.761055 | 0.005 |
| Standard deviation (W) | 1.615597 | 1.614363 | 0.018 |

## Radiation from a black enclosure

A surface at 4 K has an area of 0.01 m² and an emissivity of 0.25. The enclosure temperature T has a uniform distribution from a = 250 K to b = 320 K.

The heat load on the surface is Q = 0.0025 m² × σ × (T⁴ − (4 K)⁴). The reference uses E[Tⁿ] = (bⁿ⁺¹ − aⁿ⁺¹)/((n + 1)(b − a)) for n = 4 and 8. The link points from the cold surface to the enclosure.

| Result | Analytical | Calculated | Tolerance |
|---|---:|---:|---:|
| Mean heat load (W) | 0.9635103 | 0.9635101 | 0.000002 |
| Mean link heat flow (W) | −0.9635103 | −0.9635101 | 0.000002 |
| Standard deviation (W) | 0.2688431 | 0.2688450 | 0.00001 |
| 95th percentile (W) | 1.4224814 | 1.4224439 | 0.0002 |

## Correlated inputs

The [Gaussian copula](https://www.mathworks.com/help/stats/simulating-dependent-random-variables-using-copulas.html) specifies correlations between normal variables. The heater temperature is the sum of the bath temperature and Q/G. In this test, both terms have normal distributions with a standard deviation of 0.2 K.

For correlation ρ, the variance of the sum is 2(1 + ρ)(0.2 K)². The table gives Monte Carlo results for ρ = −0.5. The [tests](../tests/uncertainty.rs) also check positive correlation and the correlation after conversion to uniform distributions.

| Heater result | Analytical | Calculated | Tolerance |
|---|---:|---:|---:|
| Mean (K) | 6.000000 | 5.999513 | 0.004 |
| Standard deviation (K) | 0.200000 | 0.200179 | 0.003 |
| Fraction at or below 6.2 K | 0.841345 | 0.843002 | 0.008 |
| Standard error of the mean (K) | 0.00078125 | 0.00078195 | 0.000012 |

## Wire with two thermal intercepts

The [wire test](../python/test_uncertainty.py) connects three wire segments in series. Two joints connect the wire to stages at 50 K and 5 K. The cold end stays at 1 K. One scale factor changes all three wire conductances. The test also varies both joint conductances and the warm boundary temperature.

The independent calculation eliminates one unknown from the two linear heat balances at the joints. For each of 4,096 samples, it calculates the heat load at the cold end from the second joint temperature. The comparison tolerance is 10⁻¹³ W.

## Sampling and convergence

Each run uses the uniform heater example with 4,096 samples in eight independent groups. The script uses seeds 0 through 47. The table compares the variation of the 48 means with the root mean square of the reported standard errors.

The standard deviation of the heater temperature is 1/√3 K. For N independent draws, the exact standard error of the mean is 1/√(3N) K. For this linear response, [Latin hypercube sampling](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.qmc.LatinHypercube.html) reduces the interval width by a factor of 512. The standard error decreases by the same factor.

| Method | Exact standard error (K) | Standard deviation of 48 means (K) | Root mean square of reported errors (K) |
|---|---:|---:|---:|
| Latin hypercube | 0.00001762 | 0.00002009 | 0.00001752 |
| Monte Carlo | 0.009021 | 0.008801 | 0.009036 |

For the 48 runs, the relative tolerances are 35% for the observed spread and 15% for the root mean square. The [Python tests](../python/test_uncertainty.py) also check the reported errors directly from the sample groups.

The sample standard deviation uses the denominator n − 1 for n solutions. Percentiles use [linear interpolation](https://numpy.org/doc/2.2/reference/generated/numpy.quantile.html) at zero-based position p(n − 1) in the sorted sample. A percentile between two discrete values can differ from every observed value.

The [network tests](../tests/uncertainty.rs) compare calculations on one and four workers. They check incomplete sample sets, disconnected links and changes in material limits. The [radiation tests](../tests/coupled.rs) compare each surface temperature and ray count with a separate calculation. A case that stops before convergence cannot contribute to the statistics.

## Run time and memory

```sh
RAYON_NUM_THREADS=1 uv run --locked python scripts/benchmark_uncertainty.py
RAYON_NUM_THREADS=4 uv run --locked python scripts/benchmark_uncertainty.py
```

The [benchmark](../scripts/benchmark_uncertainty.py) ran on an Apple M1 Pro with 16 GiB of memory and a Rust 1.90.0 release build. Each series has one warm-up run and five timed runs. The table gives the range of the medians from two series. Times include process startup, input and output, the nominal calculation, sample solutions and statistics.

| Model | Samples | Workers | Time (ms) | Samples per second | Peak resident memory (MiB) |
|---|---:|---:|---:|---:|---:|
| Heated part | 131,072 | 1 | 80.32–81.33 | 1,611,552–1,631,953 | 14.0–15.0 |
| Heated part | 131,072 | 4 | 39.82–46.18 | 2,838,369–3,291,516 | 18.7–18.8 |
| Two-stage cooler | 32,768 | 1 | 182.63–193.85 | 169,035–179,421 | 8.4–8.5 |
| Two-stage cooler | 32,768 | 4 | 73.55–74.85 | 437,781–445,513 | 10.5 |
| Bar with a joint | 256 | 1 | 70.06–70.87 | 3,612–3,654 | 4.9 |
| Bar with a joint | 256 | 4 | 28.37–29.12 | 8,793–9,023 | 6.0–6.3 |

Each study uses eight groups, seed 42 and Latin hypercube sampling. The [heated part](../examples/uncertainty.json) has one input and two results. The [cooler](../python/temperature_limits.py) has four inputs and two results. The [bar](../examples/contacts.json) has one input and one result. Each bar calculation includes automatic mesh refinement. All cases have solutions. The reports omit individual sample rows.
