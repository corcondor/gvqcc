from pathlib import Path
import hashlib, json, math, re, shutil, struct, zipfile

EXPECTED = {"invsqrt.kmb", "dqi.kmb", "dfthcsos/submission.npz"} | {
    f"dfthcsos/angle_k_{k}.kmb" for k in range(15)
}
MAGIC = bytes.fromhex("d750c7d5c329d326e3cc9f6834f2b8bf")
DQI_PREFIX = "091097cf"  # historical partial fingerprint; NOT a full release pin
REF_COST = {"invsqrt": 2076774.233715282, "dqi": 24439463583672.93,
            "dfthcsos": 3355599588.3155375}

def require(ok, message):
    if not ok:
        raise ValueError(message)

def digest(stream):
    h = hashlib.sha256()
    for chunk in iter(lambda: stream.read(4 * 1024 * 1024), b""):
        h.update(chunk)
    return h.hexdigest()

def sha256(path):
    with Path(path).open("rb") as f:
        return digest(f)

def full_hash(value):
    return isinstance(value, str) and re.fullmatch(r"[0-9a-f]{64}", value) is not None

def inspect_zip(path, stage=None):
    """Read every member through CRC validation, using bounded memory."""
    path = Path(path)
    members = {}
    with zipfile.ZipFile(path) as z:
        files = [i for i in z.infolist() if not i.is_dir()]
        names = [i.filename for i in files]
        require(len(names) == len(EXPECTED) and set(names) == EXPECTED,
                "Not the exact 18-file KMB submission layout (or duplicate files)")
        for info in sorted(files, key=lambda i: i.filename):
            name = info.filename
            header = b""
            h = hashlib.sha256()
            dest = None
            try:
                if stage is not None:
                    out = Path(stage) / name
                    out.parent.mkdir(parents=True, exist_ok=True)
                    dest = out.open("xb")
                with z.open(info) as source:
                    for chunk in iter(lambda: source.read(4 * 1024 * 1024), b""):
                        if len(header) < 104:
                            header = (header + chunk[:104])[:104]
                        h.update(chunk)
                        if dest is not None:
                            dest.write(chunk)
            finally:
                if dest is not None:
                    dest.close()
            entry = {"sha256": h.hexdigest(), "bytes": info.file_size,
                     "crc32": f"{info.CRC:08x}"}
            if name.endswith(".kmb"):
                require(len(header) >= 32 and header[:16] == MAGIC,
                        f"Unexpected KickMix header: {name}")
                version, q, bits, registers = struct.unpack_from("<4I", header, 16)
                entry.update(kmb_version=version, qubits=q, classical_bits=bits,
                             registers=registers)
            members[name] = entry
    return members

def validate_candidate(members):
    require(set(members) == EXPECTED, "Unexpected member set")
    require(members["dqi.kmb"]["sha256"].startswith(DQI_PREFIX),
            "Wrong DQI lineage: do not substitute another circuit")
    require(members["dqi.kmb"]["qubits"] == 900, "Unexpected DQI width")
    require(members["invsqrt.kmb"]["qubits"] == 36, "Unexpected InvSqrt width")
    for name in EXPECTED - {"dqi.kmb", "invsqrt.kmb", "dfthcsos/submission.npz"}:
        require(0 < members[name]["qubits"] <= 128, f"ANGLE width cap: {name}")

def compare_manifest(archive, actual, manifest, receipt):
    require(manifest.get("schema") == "gvqcc-highscore-v2-release-v1", "Unexpected manifest schema")
    require(full_hash(manifest.get("archive_sha256")), "Full ZIP SHA-256 is required")
    require(full_hash(manifest.get("original_receipt_sha256")), "Full original receipt SHA-256 is required")
    require(sha256(archive) == manifest["archive_sha256"], "ZIP digest mismatch")
    require(sha256(receipt) == manifest["original_receipt_sha256"], "Original receipt digest mismatch")
    require(set(manifest.get("members", {})) == EXPECTED, "Manifest must pin all 18 files")
    for name, entry in actual.items():
        saved = manifest["members"][name]
        require(full_hash(saved.get("sha256")) and entry["sha256"] == saved["sha256"]
                and entry["bytes"] == saved["bytes"], f"Member mismatch: {name}")

def combined(costs):
    require(set(costs) == set(REF_COST), "Missing benchmark costs")
    require(all(math.isfinite(c) and c > 0 for c in costs.values()), "Invalid cost")
    return math.exp(sum(math.log(REF_COST[k] / costs[k]) for k in REF_COST) / 3)

if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser(description="Capture exact owner-supplied release bytes; this does not verify the reported score.")
    p.add_argument("archive", type=Path)
    p.add_argument("original_receipt", type=Path)
    p.add_argument("--out", type=Path, default=Path("release_manifest.json"))
    args = p.parse_args()
    require(args.original_receipt.is_file(), "Original receipt required")
    json.loads(args.original_receipt.read_text(encoding="utf-8"))
    members = inspect_zip(args.archive)
    validate_candidate(members)
    manifest = {"schema": "gvqcc-highscore-v2-release-v1",
                "archive_sha256": sha256(args.archive),
                "original_receipt_sha256": sha256(args.original_receipt),
                "members": members,
                "capture_scope": "owner-supplied bytes; receipt-to-archive provenance not certified"}
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)
    print("Captured exact archive, receipt and 18 member digests. Confirm original provenance before publication.")
