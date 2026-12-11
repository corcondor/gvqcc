"""Check the archived KMB payloads without generating uncompressed files."""
from argparse import ArgumentParser
from hashlib import file_digest, sha256
import json
from pathlib import Path

import zstandard as zstd


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("directory", type=Path, nargs="?", default=Path(__file__).resolve().parent)
    args = cli.parse_args()
    manifest = json.loads((args.directory / "KMB_MANIFEST.json").read_text(encoding="utf-8"))
    for row in manifest["artifacts"]:
        path = args.directory / row["path"]
        with path.open("rb") as f:
            assert file_digest(f, "sha256").hexdigest() == row["zstd_sha256"], path
        with path.open("rb") as f, zstd.ZstdDecompressor().stream_reader(f) as raw:
            size = 0
            h = sha256()
            while chunk := raw.read(1024 * 1024):
                h.update(chunk)
                size += len(chunk)
            assert size == row["bytes"] and h.hexdigest() == row["sha256"], path
        receipt = json.loads((args.directory / row["verification"]).read_text(encoding="utf-8"))
        assert row["sha256"] == receipt["sha256"] and not any(receipt["error_counts"].values())
        with (args.directory / row["raw_receipt"]).open("rb") as f:
            assert file_digest(f, "sha256").hexdigest() == row["raw_receipt_sha256"]
        print(f'{row["sha256"]} {path.name}', flush=True)
    print(f'{len(manifest["artifacts"])} archived KMBs matched their raw SHA-256 and receipts.')


if __name__ == "__main__":
    main()
