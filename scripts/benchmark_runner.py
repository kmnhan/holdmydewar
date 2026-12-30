"""Time a complete holdmydewar process and read the peak resident memory."""

import json
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))

import holdmydewar as hmd

ROOT = hmd.ROOT


def run(command, model):
    args = [str(hmd._executable()), command]
    timer = Path("/usr/bin/time")
    if timer.exists() and sys.platform in ("darwin", "linux"):
        args = [
            str(timer),
            *(
                ["-l"]
                if sys.platform == "darwin"
                else ["-f", "%M maximum resident set size"]
            ),
            *args,
        ]
    data = json.dumps(model, allow_nan=False)
    start = time.perf_counter()
    result = subprocess.run(args, capture_output=True, input=data, text=True)
    elapsed = time.perf_counter() - start
    if result.returncode not in (0, 2):
        raise RuntimeError(result.stderr)
    r = json.loads(result.stdout)
    peak = next(
        (
            int(row.split()[0]) / (1024**2 if sys.platform == "darwin" else 1024)
            for row in result.stderr.splitlines()
            if "maximum resident set size" in row
        ),
        None,
    )
    return elapsed, peak, r
