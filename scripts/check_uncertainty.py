"""Compare holdmydewar input uncertainty with analytical probability distributions."""

import json
import math
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))

import holdmydewar as hmd


def example(name):
    return json.loads((hmd.ROOT / f"examples/{name}.json").read_text())


def calculate(model):
    r = hmd.uncertainty(model)
    if r["failed"] or "error" in r["nominal"] or r["solved"] != model["samples"]:
        raise AssertionError((r["nominal"], r["failures"]))
    return r["outputs"]


def check(name, actual, reference, tolerance):
    print(
        f"{name:32} {reference:14.8g} {actual:14.8g} {abs(actual - reference):12.4g} {tolerance:12.4g}"
    )
    if not math.isclose(actual, reference, abs_tol=tolerance, rel_tol=0):
        raise AssertionError(f"{name} exceeds tolerance")


def contact():
    model = example("uncertainty")
    model.update(samples=65536)
    model["model"]["solve"]["links"][0]["law"] = dict(
        kind="contact", area_m2=0.001, h_w_m2k=100
    )
    model["parameters"] = [
        dict(
            name="h",
            path=["links", "mount", "law", "h_w_m2k"],
            distribution=dict(kind="log_uniform", min=50, max=200),
        )
    ]
    t = calculate(model)["heater_k"]
    # The rise 200/h is log-uniform on [1, 4] K.
    mean = 3 / math.log(4)
    sd = math.sqrt(15 / (2 * math.log(4)) - mean**2)
    check("Joint mean (K)", t["mean"], 4 + mean, 5e-6)
    check("Joint standard deviation (K)", t["std_dev"], sd, 2e-5)
    check("Joint 95th percentile (K)", t["quantiles"][2]["value"], 4 + 4**0.95, 0.001)
    check(
        "Joint fraction at 6.5 K",
        t["limits"]["fraction_within"],
        math.log(2.5) / math.log(4),
        1 / 8192,
    )


def rod():
    # Two independent inputs. E[(kA)^2] = E[k^2] E[A^2].
    a, b, c = 0.0005, 0.001, 0.002
    mu, sigma = 10, 0.2
    prefix = ["links", "bar", "law"]
    model = dict(
        model={"solve": example("conduction")},
        parameters=[
            dict(
                name="area",
                path=[*prefix, "geometry", "area_m2"],
                distribution=dict(kind="triangular", min=a, mode=b, max=c),
            ),
            dict(
                name="k",
                path=[*prefix, "material", "k_w_mk"],
                distribution=dict(kind="lognormal", median=mu, log_std_dev=sigma),
            ),
        ],
        outputs=[dict(name="power", path=["links", "bar", "heat_w"])],
        samples=65536,
        replicates=8,
        seed=53,
    )
    q = calculate(model)["power"]
    gradient = 40 / 0.1
    mean = gradient * ((a + b + c) / 3) * mu * math.exp(sigma**2 / 2)
    second = (
        gradient**2
        * (a * a + b * b + c * c + a * b + b * c + c * a)
        / 6
        * mu**2
        * math.exp(2 * sigma**2)
    )
    check("Rod mean (W)", q["mean"], mean, 0.005)
    check(
        "Rod standard deviation (W)", q["std_dev"], math.sqrt(second - mean**2), 0.018
    )


def radiation():
    # Q = sigma A e (T^4 - 4^4) for a gray surface inside a black enclosure.
    a, b = 250, 320
    model = example("uncertainty")
    model.update(samples=65536)
    network = model["model"]["solve"]
    network["nodes"][1] = dict(name="room", fixed_k=295)
    network["links"] = [
        dict(
            name="IR",
            **{"from": "bath"},
            to="room",
            law=dict(
                kind="radiation",
                area_m2=0.01,
                emissivity=0.25,
                other_area_m2=0.5,
                other_emissivity=1,
            ),
        )
    ]
    model["parameters"] = [
        dict(
            name="room",
            path=["nodes", "room", "fixed_k"],
            distribution=dict(kind="uniform", min=a, max=b),
        )
    ]
    model["outputs"] = [
        dict(name="load", path=["nodes", "bath", "load_w"]),
        dict(name="link", path=["links", "IR", "heat_w"]),
    ]
    result = calculate(model)
    q = result["load"]
    factor = 5.670374419e-8 * 0.01 * 0.25
    fourth = (b**5 - a**5) / (5 * (b - a))
    eighth = (b**9 - a**9) / (9 * (b - a))
    mean = factor * (fourth - 4**4)
    check("Radiation mean (W)", q["mean"], mean, 2e-6)
    check("Link mean (W)", result["link"]["mean"], -mean, 2e-6)
    check(
        "Radiation std. deviation (W)",
        q["std_dev"],
        factor * math.sqrt(eighth - fourth**2),
        1e-5,
    )
    check(
        "Radiation 95th percentile (W)",
        q["quantiles"][2]["value"],
        factor * ((a + 0.95 * (b - a)) ** 4 - 4**4),
        2e-4,
    )


def normals():
    model = example("uncertainty")
    rho = -0.5
    model.update(
        samples=65536,
        method="monte_carlo",
        parameters=[
            dict(
                name="bath",
                path=["nodes", "bath", "fixed_k"],
                distribution=dict(kind="normal", mean=4, std_dev=0.2),
            ),
            dict(
                name="power",
                path=["nodes", "heater", "power_w"],
                distribution=dict(kind="normal", mean=0.2, std_dev=0.02),
            ),
        ],
        gaussian_copula=dict(
            parameters=["power", "bath"], correlation=[[1, rho], [rho, 1]]
        ),
    )
    model["outputs"][0]["upper"] = 6.2
    t = calculate(model)["heater_k"]
    reference = statistics.NormalDist(6, math.sqrt(2 * (1 + rho)) * 0.2)
    check("Correlated mean (K)", t["mean"], reference.mean, 0.004)
    check("Correlated std. deviation (K)", t["std_dev"], reference.stdev, 0.003)
    check(
        "Correlated fraction at 6.2 K",
        t["limits"]["fraction_within"],
        reference.cdf(6.2),
        0.008,
    )
    check(
        "Correlated mean error (K)",
        t["mean_se"],
        reference.stdev / math.sqrt(model["samples"]),
        1.2e-5,
    )


def sampling():
    model = example("uncertainty")
    model["samples"] = 4096
    for method in ["latin_hypercube", "monte_carlo"]:
        model["method"] = method
        n = model["samples"]
        # For a linear uniform response, a stratum reduces the width by m.
        m = n // model["replicates"] if method == "latin_hypercube" else 1
        exact = 1 / math.sqrt(3 * n) / m
        runs = [calculate(dict(model, seed=i))["heater_k"] for i in range(48)]
        estimates = [r["mean"] for r in runs]
        rms = math.sqrt(statistics.mean(r["mean_se"] ** 2 for r in runs))
        check(f"{method} scatter (K)", statistics.stdev(estimates), exact, 0.35 * exact)
        check(f"{method} RMS SE (K)", rms, exact, 0.15 * exact)


if __name__ == "__main__":
    print(
        f"{'Result':32} {'Analytical':>14} {'Calculated':>14} {'Abs. error':>12} {'Tolerance':>12}"
    )
    contact()
    rod()
    radiation()
    normals()
    sampling()
