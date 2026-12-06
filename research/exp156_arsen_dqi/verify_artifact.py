"""Check the exp-156 distribution and its decompressed KMB in place."""

import hashlib
import lzma
from pathlib import Path


COMPRESSED_SHA256 = "0cc8e2f7185ad762ee7b03f968979910c0f8af120272e39ad3d573bac0362dc4"
KMB_SHA256 = "6faebf1cc1f0920ca413b59d484f61d7ef281cde4e4cc135765663842e9d177d"


def main():
    path = Path(__file__).with_name("dqi.kmb.xz")
    with path.open("rb") as compressed:
        compressed_sha = hashlib.file_digest(compressed, "sha256").hexdigest()
    if compressed_sha != COMPRESSED_SHA256:
        raise SystemExit(f"Unexpected XZ SHA-256: {compressed_sha}")

    with lzma.open(path, "rb") as unpacked:
        kmb_sha = hashlib.file_digest(unpacked, "sha256").hexdigest()
    if kmb_sha != KMB_SHA256:
        raise SystemExit(f"Unexpected KMB SHA-256: {kmb_sha}")

    print(f"XZ  SHA-256 {compressed_sha}")
    print(f"KMB SHA-256 {kmb_sha}")


if __name__ == "__main__":
    main()
