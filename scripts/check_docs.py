"""Check local documentation links and run the holdmydewar example tables."""

import json
import re
import subprocess
import sys
from decimal import Decimal
from pathlib import Path
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1]
LIBRARY = ROOT / "examples/README.md"
ROW = re.compile(
    r"\| `holdmydewar ([a-z-]+) (examples/[\w-]+\.json)` "
    r"\| `([^`]+)` \| ([-+]?\d+(?:\.\d+)?(?:e[+-]?\d+)?) (\S+) \|"
)


def anchors(path):
    """Return the heading IDs used in links to our Markdown files."""
    headings = re.findall(r"^#+ (.+)$", path.read_text(encoding="utf-8"), re.M)
    return {re.sub(r"[^\w -]", "", h.lower()).replace(" ", "-") for h in headings}


def check_links():
    count = 0
    for folder in (ROOT, ROOT / "docs", ROOT / "examples", ROOT / "development"):
        for path in sorted(folder.glob("*.md")):
            for number, line in enumerate(
                path.read_text(encoding="utf-8").splitlines(), 1
            ):
                for link in re.findall(r"\]\(([^)]+)\)", line):
                    url = urlsplit(link)
                    if url.scheme or url.netloc:
                        continue
                    target = path.parent / unquote(url.path) if url.path else path
                    if not target.exists() or (
                        url.fragment and unquote(url.fragment) not in anchors(target)
                    ):
                        raise ValueError(
                            f"{path.relative_to(ROOT)}:{number}: broken link {link}"
                        )
                    count += 1
    print(f"Checked {count} local links.")


def check_result(result, field, number, unit):
    value = result
    for part in re.sub(r"\[(\d+)\]", r".\1", field).lstrip(".").split("."):
        value = value[int(part) if part.isdecimal() else part]
    expected = Decimal(number)
    # A rounded value represents half a unit on either side of its last digit.
    exponent = expected.as_tuple().exponent
    if not isinstance(exponent, int):
        raise ValueError(f"Expected a finite reference value for {field}")
    tolerance = Decimal("0.5").scaleb(exponent)
    if abs(value - expected) > tolerance:
        raise ValueError(f"{field} = {value}, expected {number}")
    suffixes = re.findall(r"_(w_m|w|k|m)(?=\.|\[|$)", field)
    if not suffixes:
        raise ValueError(f"unknown unit for {field}")
    expected_unit = {"w": "W", "k": "K", "m": "m", "w_m": "W/m"}[suffixes[-1]]
    if unit != expected_unit:
        raise ValueError(f"{field} uses {expected_unit}, found {unit}")


def check_examples(
    binary: Path, *, env: dict[str, str] | None = None
) -> dict[tuple[str, str], str]:
    """Verify each documented value and return the complete solver reports."""
    help_text = subprocess.check_output([binary, "--help"], encoding="utf-8", env=env)
    commands = set(re.findall(r"^  ([a-z-]+)  +", help_text, re.M))
    if not commands:
        raise ValueError("No commands found in the holdmydewar help text.")
    checked = {}
    library = LIBRARY.read_text(encoding="utf-8")
    for number, line in enumerate(library.splitlines(), 1):
        if not line.startswith("| `holdmydewar "):
            continue
        match = ROW.fullmatch(line)
        if not match or match[1] not in commands:
            raise ValueError(f"examples/README.md:{number}: invalid example row")
        command, filename, field, expected, unit = match.groups()
        # Accept only a solver command and a single example file. Never run a shell.
        output = subprocess.run(
            [binary, command, filename],
            cwd=ROOT,
            encoding="utf-8",
            capture_output=True,
            env=env,
        )
        try:
            if output.returncode:
                raise ValueError(output.stderr.strip())
            result = json.loads(output.stdout, parse_float=Decimal)
            check_result(result, field, expected, unit)
        except (IndexError, KeyError, TypeError, ValueError) as err:
            raise ValueError(
                f"examples/README.md:{number}: {command} {filename}: {err}"
            ) from err
        checked[command, filename] = output.stdout
    missing = commands - {cmd for cmd, _ in checked}
    if missing:
        raise ValueError(f"Commands without an example: {sorted(missing)}")
    # Some inputs, such as the sweep axes, are arguments to a Python example.
    used = {name for _, name in checked}
    used.update(re.findall(r"--[\w-]+ (examples/[\w-]+\.json)\b", library))
    inputs = {
        p.relative_to(ROOT).as_posix() for p in (ROOT / "examples").glob("*.json")
    }
    if inputs - used:
        raise ValueError(f"Inputs without an example: {sorted(inputs - used)}")
    print(f"Checked {len(checked)} examples for {len(commands)} commands.")
    return checked


if __name__ == "__main__":
    sys.path.insert(0, str(ROOT / "python"))
    import holdmydewar as hmd

    try:
        check_links()
        check_examples(hmd._executable())
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        sys.exit(str(error))
