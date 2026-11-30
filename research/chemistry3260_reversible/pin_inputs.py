"""Reject a different NPZ or any different complete loader before searching."""
import hashlib,json
from pathlib import Path


def pin(source):
    manifest=json.loads((Path(__file__).resolve().parent/'source_manifest.json').read_text())
    assert hashlib.sha256((source/'submission.npz').read_bytes()).hexdigest()==manifest['npz_sha256']
    for item in manifest['banks']:
        p=source/f"angle_k_{item['bank']}.kmb"
        assert hashlib.sha256(p.read_bytes()).hexdigest()==item['sha256'],str(p)
    return manifest
