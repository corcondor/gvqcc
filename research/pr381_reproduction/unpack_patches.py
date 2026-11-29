#!/usr/bin/env python3
"""Restore the four large physical patch files exactly; no simulation."""
from pathlib import Path
import gzip, hashlib
root = Path(__file__).resolve().parent
expected = {}
for line in (root / "SHA256SUMS").read_text().splitlines():
    digest, name = line.split("  ", 1)
    expected[name] = digest
for src in sorted((root / "pr372/observed").glob("patch_*.txt.gz")):
    data = gzip.decompress(src.read_bytes())
    dest = src.with_suffix("")
    name = dest.relative_to(root).as_posix()
    if hashlib.sha256(data).hexdigest() != expected[name]:
        raise SystemExit("SHA256 mismatch: " + name)
    if dest.exists() and dest.read_bytes() != data:
        raise SystemExit("Refusing to overwrite different file: " + name)
    dest.write_bytes(data)
for name, digest in expected.items():
    if hashlib.sha256((root / name).read_bytes()).hexdigest() != digest:
        raise SystemExit("SHA256 mismatch: " + name)
print(f"Verified {len(expected)} source files against the archive checksums.")
