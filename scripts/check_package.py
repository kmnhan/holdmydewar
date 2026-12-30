"""Build a source archive and wheel. Test the wheel outside the checkout."""

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tomllib
import zipfile
from pathlib import Path
from tempfile import TemporaryDirectory

from benchmark_rays import benchmark
from check_docs import check_examples

ROOT = Path(__file__).resolve().parents[1]
with (ROOT / "Cargo.toml").open("rb") as manifest:
    VERSION = tomllib.load(manifest)["package"]["version"]
README = (ROOT / "README.md").read_text(encoding="utf-8")


def build(directory: Path, source: Path | None) -> None:
    # Rust includes paths to Cargo dependencies in panic messages.
    env = os.environ.copy()
    home = Path(env.get("CARGO_HOME", Path.home() / ".cargo")).resolve()
    flags = env.get(
        "CARGO_ENCODED_RUSTFLAGS", "\x1f".join(env.get("RUSTFLAGS", "").split())
    )
    env["CARGO_ENCODED_RUSTFLAGS"] = "\x1f".join(
        filter(None, [flags, f"--remap-path-prefix={home}=cargo"])
    )
    subprocess.run(["uv", "lock", "--check"], cwd=ROOT, check=True)
    # Maturin defaults to native Linux tags in PEP 517 builds. PyPI requires
    # a portable tag. Fail the build if the platform check cannot assign one.
    command: list[str | Path] = [
        "uv",
        "build",
        "--out-dir",
        directory,
        "--config-setting=maturin.build-args=--compatibility=pypi",
    ]
    if source is not None:
        command.extend(["--wheel", source])
    subprocess.run(command, cwd=ROOT, env=env, check=True)


def check_archives(source: Path, wheel: Path) -> None:
    tracked = set(
        subprocess.check_output(
            ["git", "ls-files", "-z"], cwd=ROOT, encoding="utf-8"
        ).split("\0")
    )
    with tarfile.open(source) as archive:
        files = {item.name.partition("/")[2] for item in archive if item.isfile()}
    unexpected = files - tracked - {"PKG-INFO"}
    required = {
        "README.md",
        "LICENSE",
        "pyproject.toml",
        "Cargo.lock",
        "rust-toolchain.toml",
        "uv.lock",
        "examples/base_temperatures.json",
        "examples/bar.msh",
        "examples/square_plates.json",
        "crates/embree/Cargo.toml",
        "crates/embree/CMakeLists.txt",
        "crates/embree/bridge.cpp",
        "crates/embree/build.rs",
        "crates/embree/src/lib.rs",
    }
    if unexpected or not required <= files:
        raise ValueError(
            f"Unexpected source files {unexpected}, missing {required - files}"
        )

    with zipfile.ZipFile(wheel) as archive:
        info = f"holdmydewar-{VERSION}.dist-info"
        metadata = archive.read(f"{info}/METADATA").decode().replace("\r\n", "\n")
        if (
            "\nRequires-Python: >=3.12\n" not in metadata
            or metadata.partition("\n\n")[2].strip() != README.strip()
        ):
            raise ValueError(
                "Check the Python requirement and README in the wheel metadata."
            )
        if (
            "License-Expression: Apache-2.0" not in metadata.splitlines()
            or "License-File: LICENSE" not in metadata.splitlines()
            or archive.read(f"{info}/licenses/LICENSE")
            != (ROOT / "LICENSE").read_bytes()
        ):
            raise ValueError("Check the Apache-2.0 metadata and license file.")
        archive.getinfo("holdmydewar/py.typed")
        # Verify the unmodified upstream files, including line endings.
        notices = {
            "holdmydewar/licenses/embree/LICENSE.txt": "cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30",
            "holdmydewar/licenses/embree/third-party-programs.txt": "29688ddc73ea2369e7e94f37f4794bf1b5ccd549b73d0debc022c4533c854a42",
        }
        for path, digest in notices.items():
            if hashlib.sha256(archive.read(path)).hexdigest() != digest:
                raise ValueError(f"Incorrect notice in wheel: {path}")
        for name in archive.namelist():
            if (
                not name.startswith(
                    (f"{info}/", f"holdmydewar-{VERSION}.data/scripts/")
                )
                and name not in notices
                and f"python/{name}" not in tracked
            ):
                raise ValueError(f"Unexpected wheel file {name}")
            if str(Path.home()).encode() in archive.read(name):
                raise ValueError(f"Local build path in {name}")


def check_reflective_shells(cli: Path, cwd: Path, env: dict[str, str]):
    # Only the report generator needs the radiation validation dependencies.
    from check_radiation import reflective_shells

    case = json.dumps(reflective_shells(), allow_nan=False).encode()

    def solve(backend: str) -> bytes:
        return subprocess.check_output(
            [cli, "coupled", "-"],
            input=case,
            cwd=cwd,
            env=env | {"HOLDMYDEWAR_RAY_BACKEND": backend},
        )

    result = solve("embree")
    if result != solve("rust"):
        raise ValueError("Reflective shell reports differ between ray searches.")
    return json.loads(result)


def check_install(
    wheel: Path, version: str, *, first_install: bool, reports: Path | None
) -> None:
    env = os.environ.copy()
    for key in (
        "HOLDMYDEWAR_BIN",
        "HOLDMYDEWAR_RAY_BACKEND",
        "PYTHONPATH",
        "VIRTUAL_ENV",
        "UV_PROJECT_ENVIRONMENT",
        "UV_PYTHON",
    ):
        env.pop(key, None)
    with TemporaryDirectory() as folder:
        cwd = Path(folder)
        scripts = cwd / ".venv" / ("Scripts" if os.name == "nt" else "bin")
        python = scripts / ("python.exe" if os.name == "nt" else "python")
        cli = scripts / ("holdmydewar.exe" if os.name == "nt" else "holdmydewar")

        def run(*args: str | Path) -> str:
            return subprocess.check_output(args, cwd=cwd, env=env, text=True)

        run("uv", "venv", "--seed", "--python", version)
        run(python, "-I", "-m", "pip", "--isolated", "install", "--no-index", wheel)
        run(
            python,
            "-I",
            "-m",
            "pip",
            "--isolated",
            "--disable-pip-version-check",
            "check",
        )
        if run(cli, "--version").strip() != f"holdmydewar {VERSION}":
            raise ValueError("The executable and package versions differ.")
        bar = json.loads(run(cli, "solve", ROOT / "examples/conduction.json"))
        if bar["links"]["bar"]["heat_w"] != 4:
            raise ValueError("The reference bar must conduct 4 W.")
        # Force initialization to catch a missing runtime even when auto would
        # successfully run the same calculation with the Rust fallback.
        plates = ROOT / "examples/square_plates.json"
        env["RAYON_NUM_THREADS"] = "4"
        default = run(cli, "trace", plates)
        env["HOLDMYDEWAR_RAY_BACKEND"] = "embree"
        forced = run(cli, "trace", plates)
        python_trace = run(
            python,
            "-I",
            "-c",
            "import json, sys, holdmydewar as hmd; "
            "print(json.dumps(hmd.trace(json.load(open(sys.argv[1])))))",
            plates,
        )
        env["HOLDMYDEWAR_RAY_BACKEND"] = "rust"
        native = run(cli, "trace", plates)
        del env["HOLDMYDEWAR_RAY_BACKEND"]
        report = json.loads(native)
        if not default == forced == native or json.loads(python_trace) != report:
            raise ValueError(
                "Triangle radiation reports differ between backends or interfaces."
            )
        if abs(report["net_absorbed_w"] - 0.91779637224) > 0.009:
            raise ValueError(
                "The square plate heat load differs from the analytical value by more than 9 mW."
            )
        example = re.search(r"^```python\n(.*?)^```$", README, re.MULTILINE | re.DOTALL)
        if not example:
            raise ValueError("Missing README example")
        result = run(python, "-I", "-c", example[1])
        if result.splitlines() != ["15 mW/K   2.900 K", "5 mW/K   3.300 K"]:
            raise ValueError(f"Unexpected README results {result}")
        # Isolate the installed package from the checkout and disable the
        # interpreter's automatic switch to UTF-8 in the C locale.
        subprocess.run(
            [python, "-I", "-X", "utf8=0", ROOT / "python" / "test_encoding.py"],
            env=env | {"LC_ALL": "C"},
            cwd=cwd,
            check=True,
        )
        if first_install:
            # All Python versions in this job use the same solver executable.
            examples = check_examples(cli, env=env)
            enclosure = benchmark(cli, [4], cwd=cwd)
            if reports is not None:
                radiation = {
                    filename: json.loads(output)
                    for (command, filename), output in examples.items()
                    if command in {"trace", "exchange"}
                }
                radiation["reflective_enclosure"] = json.loads(enclosure)
                radiation["reflective_shells"] = check_reflective_shells(cli, cwd, env)
                reports.write_text(
                    json.dumps(radiation, indent=2, sort_keys=True, allow_nan=False)
                    + "\n",
                    encoding="utf-8",
                    newline="\n",
                )
            # A target install keeps the solver outside the interpreter's bin directory.
            target = cwd / "alternate site"
            run(
                "uv",
                "pip",
                "install",
                "--python",
                python,
                "--target",
                target,
                "--no-index",
                wheel,
            )
            env["PYTHONPATH"] = str(target)
            if run(python, "-S", "-c", example[1]) != result:
                raise ValueError("The target installation gave different results.")
        print(
            f"{run(python, '--version').strip()} passed the CLI, Python and Embree checks."
        )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--python", nargs="+", default=[sys.executable], help="Python versions to test."
    )
    parser.add_argument("--out-dir", type=Path, default=ROOT / "dist")
    parser.add_argument(
        "--reports",
        type=Path,
        help="Write the installed solver's radiation reports to this JSON file.",
    )
    parser.add_argument(
        "--from-sdist",
        type=Path,
        help="Build and test a wheel from this release archive. Output only the wheel.",
    )
    args = parser.parse_args()
    with TemporaryDirectory() as folder:
        directory = Path(folder)
        source = args.from_sdist.resolve() if args.from_sdist else None
        build(directory, source)
        if source is None:
            (source,) = directory.glob("*.tar.gz")
        (wheel,) = directory.glob("*.whl")
        check_archives(source, wheel)
        for index, version in enumerate(args.python):
            check_install(
                wheel,
                version,
                first_install=index == 0,
                reports=args.reports,
            )
        args.out_dir.mkdir(parents=True, exist_ok=True)
        if not args.from_sdist:
            print(shutil.copy2(source, args.out_dir))
        print(shutil.copy2(wheel, args.out_dir))


if __name__ == "__main__":
    main()
