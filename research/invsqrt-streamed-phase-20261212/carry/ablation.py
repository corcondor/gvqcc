"""Whole-KMB control experiment, holding the optimized table fixed.

Use with a pinned verifier and one shot per legal input. Writes only to a
temporary directory. Keep any nonzero status as a counterexample.
"""

import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path

from slim import build


def run():
    verifier = Path(sys.argv[1]).resolve()
    expected = "ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a"
    if hashlib.sha256(verifier.read_bytes()).hexdigest() != expected:
        raise ValueError("verifier SHA mismatch")
    outputs = []
    with tempfile.TemporaryDirectory() as tmp:
        for threshold in (39, 40, 41):
            target = str(Path(tmp) / "ablate.kmb")
            from contextlib import redirect_stdout
            from io import StringIO

            stats = StringIO()
            with redirect_stdout(stats):
                build(
                    (30, 18, 10, 38, 40, threshold),
                    Path(__file__).with_name("coefficients.json"),
                    target,
                )
            proc = subprocess.run(
                [
                    sys.executable,
                    str(verifier),
                    target,
                    "--max-workers",
                    "3",
                    "--batch-size",
                    "2044",
                    "--shots-per-x",
                    "1",
                ],
                capture_output=True,
                check=False,
                text=True,
            )
            result = json.loads(proc.stdout)
            if proc.returncode and result.get("status") != "FAIL":
                raise RuntimeError(proc.stderr)
            outputs.append(
                {
                    "threshold": threshold,
                    "build": json.loads(stats.getvalue()),
                    "official": result,
                }
            )
    print(json.dumps(outputs, indent=2))


if __name__ == "__main__":
    run()
