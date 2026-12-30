"""Calculate stage and component temperatures for a two-stage cooler.

The default model uses a sample load map. A CSV file replaces the map for
the specified pair of stages. The order of the stage names must agree with
the order of the CSV columns.
"""

import argparse
import csv
import json
import sys
from pathlib import Path

import holdmydewar as hmd
from _example_args import EXAMPLES, finite_number


def print_ranges(report):
    nominal = report["nominal"]
    rows = [row for row in report["cases"] if "solution" in row]
    print(f"{report['solved']} grid cases solved, {report['failed']} failed.")
    if report["failed"]:
        print("The ranges include only cases with a solution.")
    if "error" in nominal:
        print(f"The nominal calculation failed. {nominal['error']}")
    if rows:
        nodes = rows[0]["solution"]["nodes"]

        def heading(title):
            print(f"\n{title}")
            print(
                f"{'Node':22} {'Nominal':>12} {'Minimum':>12} {'Case':>6}"
                f" {'Maximum':>12} {'Case':>6}"
            )

        def line(n, key):
            base = (
                f"{nominal['solution']['nodes'][n][key]:12.6f}"
                if "solution" in nominal
                else f"{'-':>12}"
            )
            values = [(r["solution"]["nodes"][n][key], r["index"]) for r in rows]
            lo, i = min(values)
            hi, j = max(values, key=lambda item: item[0])
            print(f"{n:22} {base} {lo:12.6f} {i:6d} {hi:12.6f} {j:6d}")

        heading("Temperature (K)")
        for n in nodes:
            line(n, "temperature_k")
        supplies_heat = False
        show_removal = False
        for n in nodes:
            values = [r["solution"]["nodes"][n]["removed_w"] for r in rows]
            if "solution" in nominal:
                values.append(nominal["solution"]["nodes"][n]["removed_w"])
            if not any(values):
                continue
            if not show_removal:
                heading("Heat removal (W)")
                show_removal = True
            line(n, "removed_w")
            supplies_heat = supplies_heat or min(values) < 0
        if supplies_heat:
            print("\nA negative value indicates a heat supply to the network.")
    for row in report["cases"]:
        if "error" in row:
            print(f"Case {row['index']} failed for {row['inputs']}. {row['error']}")


def print_rows(model, axes, report):
    names = [n["name"] for n in model["nodes"]]
    labels = [a["name"] for a in axes]
    cols = [(n, k) for n in names for k in ("temperature_k", "removed_w")]
    table = csv.writer(sys.stdout, lineterminator="\n")
    table.writerow(
        [
            "case",
            *(f"input.{label}" for label in labels),
            *(f"{n}.{k}" for n, k in cols),
            "max_residual_w",
            "imbalance_w",
            "error",
        ]
    )
    for row in report["cases"]:
        inputs = [row["inputs"][label] for label in labels]
        if "error" in row:
            table.writerow(
                [row["index"], *inputs, *([""] * (len(cols) + 2)), row["error"]]
            )
        else:
            s = row["solution"]
            table.writerow(
                [
                    row["index"],
                    *inputs,
                    *(s["nodes"][n][k] for n, k in cols),
                    s["max_residual_w"],
                    s["imbalance_w"],
                    "",
                ]
            )


def main():
    p = argparse.ArgumentParser(
        description=__doc__,
        epilog="For the input fields and units, see docs/physics.md.",
    )
    p.add_argument(
        "--network",
        type=Path,
        default=EXAMPLES / "base_temperatures.json",
        metavar="FILE",
        help="Read a JSON network. The default is examples/base_temperatures.json.",
    )
    p.add_argument(
        "--csv",
        type=Path,
        metavar="FILE",
        help="Read the load map columns first_w,second_w,first_k,second_k.",
    )
    p.add_argument(
        "--nodes",
        nargs=2,
        default=["first", "second"],
        metavar=("FIRST", "SECOND"),
        help="With --csv, specify the stage names. The defaults are first and second.",
    )
    p.add_argument(
        "--initial-w",
        nargs=2,
        type=finite_number,
        metavar=("Q1", "Q2"),
        help="With --csv, set the two initial loads in W. Both must be inside the grid.",
    )
    p.add_argument(
        "--save-model",
        type=Path,
        metavar="FILE",
        help="Save the complete network after the nominal calculation succeeds.",
    )
    p.add_argument(
        "--sweep",
        type=Path,
        metavar="FILE",
        help="Read a JSON array of parameter axes.",
    )
    output = p.add_mutually_exclusive_group()
    output.add_argument(
        "--json", action="store_true", help="Write the complete result in JSON format."
    )
    output.add_argument(
        "--rows",
        action="store_true",
        help="With --sweep, write a CSV row for each case, including errors.",
    )
    args = p.parse_args()
    if args.rows and not args.sweep:
        p.error("--rows requires --sweep")
    try:
        model = json.loads(args.network.read_text(encoding="utf-8"))
        if args.csv:
            new = hmd.load_map_csv(args.csv, args.nodes, initial_w=args.initial_w)
            tables = model.setdefault("load_maps", [])
            matching = [
                i for i, table in enumerate(tables) if table["nodes"] == args.nodes
            ]
            if len(matching) > 1:
                raise ValueError("Specify only one load map for this pair of stages.")
            if matching:
                tables[matching[0]] = new
            else:
                tables.append(new)
        elif args.initial_w is not None or args.nodes != ["first", "second"]:
            p.error("--initial-w and --nodes require --csv")
        if args.sweep:
            axes = json.loads(args.sweep.read_text(encoding="utf-8"))
            result = hmd.sweep(model, axes)
        else:
            result = hmd.solve(model)
        if args.save_model:
            if args.sweep and "error" in result["nominal"]:
                p.error(
                    f"The nominal calculation failed. holdmydewar did not save the model. {result['nominal']['error']}"
                )
            if args.save_model.resolve() in {
                args.network.resolve(),
                args.csv and args.csv.resolve(),
                args.sweep and args.sweep.resolve(),
            }:
                p.error("Use a different file for the output.")
            args.save_model.write_text(
                json.dumps(model, indent=2, allow_nan=False) + "\n", encoding="utf-8"
            )
    except (OSError, ValueError, TypeError, KeyError) as e:
        p.error(str(e))
    if args.json:
        print(json.dumps(result, indent=2, allow_nan=False))
    elif args.rows:
        print_rows(model, axes, result)
    elif args.sweep:
        print_ranges(result)
    if args.sweep:
        if result["failed"] or "error" in result["nominal"]:
            if args.rows and "error" in result["nominal"]:
                print(
                    f"The nominal calculation failed. {result['nominal']['error']}",
                    file=sys.stderr,
                )
            raise SystemExit(1)
        return
    if args.json:
        return
    print(
        f"{'Node':16} {'Temperature (K)':>16} {'Applied (W)':>14} {'Removed (W)':>14} {'Residual (W)':>14}"
    )
    for name, n in result["nodes"].items():
        print(
            f"{name:16} {n['temperature_k']:16.5f} {n['applied_w']:14.7f} "
            f"{n['removed_w']:14.7f} {n['residual_w']:14.2e}"
        )
    print(f"\nMaximum node residual  {result['max_residual_w']:.2e} W")
    print(f"Network imbalance      {result['imbalance_w']:.2e} W")
    if any(n["removed_w"] < 0 for n in result["nodes"].values()):
        print("A negative value in Removed (W) indicates a heat supply to the network.")


if __name__ == "__main__":
    main()
