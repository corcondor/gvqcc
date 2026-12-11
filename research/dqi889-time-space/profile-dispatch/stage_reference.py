"""Stage the pinned #682 reproduction inputs without modifying the worktree."""

import argparse
import hashlib
from pathlib import Path
import subprocess


UPSTREAM = "6483963a8f3d709504de4e7828683c8d4bdddaf8"
INTEGRATION = "157a6702da61297ff446a5f8924862e1c719605e"
ROOT = "research/dqi_half_forney_integrated"
INTEGRATION_ROOT = "research/dqi-unified-integration-20261211"
UPSTREAM_FILES = (
    "solve.py", "deferred.py", "integrated.cpp", "packed_return.py",
    "packed_quotient.py", "odd_return.py", "rank42.py", "forney.py",
    "reference_solve.py", "native.py", "DEFERRED.md", "README.md",
)
INTEGRATION_FILES = (
    "reproduce.sh", "weighted888.py", "gapped888.py",
    "SOURCE_SHA256SUMS", "KMB_SHA256SUMS", "INTEGRATION_JA.md",
)


def load(repo, revision, path):
    return subprocess.check_output(["git", "-C", str(repo), "show", f"{revision}:{path}"])


def stage(repo, output):
    output.mkdir(parents=True)
    files = {
        **{name: load(repo, UPSTREAM, f"{ROOT}/{name}") for name in UPSTREAM_FILES},
        **{name: load(repo, INTEGRATION, f"{INTEGRATION_ROOT}/{name}") for name in INTEGRATION_FILES},
    }

    def patch(name, old, new):
        old, new = old.encode(), new.encode()
        assert files[name].count(old) == 1, name
        files[name] = files[name].replace(old, new)

    patch("solve.py", "c=f.Circuit();c.q=900;c.c=0", "c=f.Circuit();c.q=888;c.c=0")
    patch("solve.py", "temp=work[4]", "temp=work[1]  # share inverse scratch only after complete HMR cleanup")
    patch("deferred.py", "rec['Q']==900", "rec['Q']==888")
    patch("deferred.py", "list(work[4])", "list(work[1])")
    patch("integrated.cpp", "Q=900", "Q=888")
    patch("integrated.cpp", "h[1]==900", "h[1]==888")
    patch("native.py", "Q==900", "Q==888")
    for entry in files["SOURCE_SHA256SUMS"].decode().splitlines():
        expected, name = entry.split()
        assert hashlib.sha256(files[name]).hexdigest() == expected, name
    for name, content in files.items():
        (output / name).write_bytes(content)
    print(f"Staged and verified {len(files['SOURCE_SHA256SUMS'].splitlines())} source hashes", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    stage(args.repo, args.output)
