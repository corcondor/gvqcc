"""Rebuild a selected measured ANGLE family and compare its serialized circuit bytes."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
FIBER = ROOT.parent
os.environ["ANGLE_J"] = "5"
os.environ["ANGLE_BETA"] = "7"
sys.path[:0] = [str(ROOT/"affine"), str(ROOT/"weighted"), str(FIBER/"joint_entry"), str(FIBER/"src")]
from rebuild import rebuild as rebuild_entry
from conjugate import build as conjugate
from verify_native_extended import verify_family

def unpack_inputs(archive, dest):
    with ZipFile(archive) as z:
        for name in ["submission.npz"] + [f"angle_k_{i}.kmb" for i in range(15)]:
            (dest/name).write_bytes(z.read(name))

def main(archive, dest):
    srczip = FIBER/"artifacts/input_precision_3225.zip"
    with ZipFile(archive) as z, TemporaryDirectory() as tmp:
        t = Path(tmp)
        if "recipe.json" in z.namelist():
            recipe = json.loads(z.read("recipe.json"))
            if "certificate" not in recipe:
                rebuild_entry(srczip, archive, dest)
                return
        if dest.exists():
            raise ValueError(f"Output directory already exists: {dest}")
        source = t/"source"
        source.mkdir()
        unpack_inputs(srczip,source)
        if "conjugation.json" in z.namelist():
            manifest = json.loads(z.read("conjugation.json"))
            if manifest["parent_npz"] != hashlib.sha256((source/"submission.npz").read_bytes()).hexdigest():
                source = t/"row630"
                rebuild_entry(srczip, ROOT/"candidates/row630.zip", source)
            if manifest["parent_npz"] != hashlib.sha256((source/"submission.npz").read_bytes()).hexdigest():
                raise ValueError("Input NPZ differs from the conjugation manifest")
            fitted = t/"fitted.npz"
            fitted.write_bytes(z.read("submission.npz"))
            conjugate(source, fitted, dest, manifest["d"], manifest["mask"], manifest["bias"])
        elif "recipe.json" not in z.namelist():
            dest.mkdir()
            unpack_inputs(srczip, dest)
            (dest/"submission.npz").write_bytes(z.read("submission.npz"))
        else:
            from finalists import emit
            emit(source, dest, recipe)
            (dest/"submission.npz").write_bytes(z.read("submission.npz"))
        for k in range(15):
            name = f"angle_k_{k}.kmb"
            if z.read(name) != (dest/name).read_bytes():
                raise ValueError(f"Rebuilt {name} differs from the measured bytes")
    result = verify_family(dest)
    if not result["pass_all"] or result["paid_toffoli_per_pass"] != 3225:
        raise ValueError("Rebuilt family failed independent circuit checks")
    print(f"{archive.name}: all 15 KMBs match, 3,225 paid/pass")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("new_output_directory", type=Path)
    opts = parser.parse_args()
    main(opts.archive, opts.new_output_directory)
