"""Run the same holdmydewar checks locally and in continuous integration."""

import argparse
import json
import os
import shlex
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def run(*args, capture=False, **env):
    print(f"+ {shlex.join(args)}", flush=True)
    return subprocess.run(
        args,
        cwd=ROOT,
        env=os.environ | env,
        check=True,
        text=True,
        stdout=subprocess.PIPE if capture else None,
    ).stdout


def build_solver():
    # Cargo knows the executable path even with a custom target directory.
    messages = run(
        "cargo",
        "build",
        "--release",
        "--locked",
        "--bin",
        "holdmydewar",
        "--message-format=json-render-diagnostics",
        capture=True,
    )
    for line in messages.splitlines():
        item = json.loads(line)
        if item.get("executable") and item["target"]["name"] == "holdmydewar":
            return item["executable"]
    sys.exit("Cargo did not report the path of the holdmydewar executable.")


def check_quality() -> None:
    tools = ("uv", "run", "--locked", "--only-dev")
    run("uv", "lock", "--check")
    run(*tools, "ruff", "check", "python", "scripts")
    run(*tools, "ruff", "format", "--check", "python", "scripts")
    run(*tools, "ty", "check")
    run(*tools, "prek", "validate-config", "prek.toml")


def check_rust() -> None:
    run("cargo", "fmt", "--all", "--", "--check")
    for config in ("--workspace", "--no-default-features"):
        run(
            "cargo",
            "clippy",
            "--locked",
            config,
            "--all-targets",
            "--",
            "-D",
            "warnings",
        )
    run("cargo", "test", "--locked", "--workspace", "--all-targets")
    run(
        "cargo",
        "test",
        "--locked",
        "--no-default-features",
        "--test",
        "rays",
        "--test",
        "ray_backends",
    )
    run("cargo", "test", "--locked", "--workspace", "--doc")
    run("cargo", "doc", "--locked", "--no-deps", RUSTDOCFLAGS="-D warnings")


def check_interfaces(binary: str) -> None:
    run(
        sys.executable,
        "-m",
        "unittest",
        "discover",
        "-s",
        "python",
        HOLDMYDEWAR_BIN=binary,
    )
    run(sys.executable, "scripts/check_docs.py", HOLDMYDEWAR_BIN=binary)


def check_references(binary: str) -> None:
    for name in ("gmsh", "fields", "contact_fields", "coupled_fields"):
        run(sys.executable, f"scripts/check_{name}.py", HOLDMYDEWAR_BIN=binary)
    run(
        sys.executable,
        "scripts/check_stepped_shell.py",
        "--full",
        HOLDMYDEWAR_BIN=binary,
    )
    run(sys.executable, "scripts/check_uncertainty.py", HOLDMYDEWAR_BIN=binary)
    for name in ("contacts", "apertures", "radiation"):
        run(
            sys.executable,
            f"scripts/check_{name}.py",
            "--full",
            HOLDMYDEWAR_BIN=binary,
        )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    scope = parser.add_mutually_exclusive_group()
    scope.add_argument(
        "--full",
        action="store_true",
        help="Include independent numerical checks and published cases.",
    )
    scope.add_argument(
        "--only",
        choices=("quality", "rust", "interfaces", "references"),
        help="Run one group of checks.",
    )
    args = parser.parse_args()
    if args.only != "quality":
        run("rustc", "--version")
    if args.only in (None, "rust"):
        run("cargo", "test", "--locked", "--test", "analytical")
    if args.only in (None, "quality"):
        check_quality()
    if args.only in (None, "rust"):
        check_rust()
    if args.only in (None, "interfaces", "references"):
        binary = build_solver()
        if args.only != "references":
            check_interfaces(binary)
        if args.full or args.only == "references":
            check_references(binary)


if __name__ == "__main__":
    try:
        main()
    except subprocess.CalledProcessError as error:
        sys.exit(error.returncode)
    except FileNotFoundError as error:
        sys.exit(str(error))
