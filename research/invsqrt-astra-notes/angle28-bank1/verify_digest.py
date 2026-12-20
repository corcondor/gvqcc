"""Recompute the canonical chemistry submission digest from 15 KMBs and six NPY members."""
import argparse, hashlib, zipfile
from pathlib import Path
EXPECTED = "1aadb2af31c9730532ebe195afb4134f76b9719b6f8b12bb4f2e354d23ead395"
def digest(folder):
    h = hashlib.sha256()
    for i in range(15):
        h.update((folder / f"angle_k_{i}.kmb").read_bytes())
    with zipfile.ZipFile(folder / "submission.npz") as z:
        for key in ("U", "W", "H2_I", "H1_I", "Hsym_lower", "tree_edges"):
            h.update(z.read(key + ".npy"))
    return h.hexdigest()
if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("folder", type=Path)
    a = p.parse_args()
    observed = digest(a.folder)
    if observed != EXPECTED:
        p.exit(1, f"SHA-256 mismatch: {observed}\n")
    print("PASS", observed)
