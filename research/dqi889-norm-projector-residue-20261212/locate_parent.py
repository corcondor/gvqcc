"""Find renamed KMBs by dimensions, then authenticate every relevant candidate."""

import argparse
from contextlib import contextmanager
import hashlib
import io
import json
import os
from pathlib import Path
import struct
import zipfile

import zstandard as zstd


MAGIC = bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf')
HASHES = {
    'b99c61417dcb39673ffa9ffc8f1a5467f0e521765cb78517c69694b6c3501e57',
    '0414dcc9078cdc7b6b23304e23301f66af470e91ca0eda8053d13c9a0c2ea7a9',
    '61c7713015369f36f30b464253113cb68a5405c0d5a75efe8926db049ac82f85',
    '10db553ca3717d4ef266d0f76f1dd1f7cb8ea8531fd7712dba0221cc23685b93',
    'd5ede4446f77330ee5306a26193a44b2dc65662d7234126e2ab2b16a32aceca9',
    'bb54dff3e5b503d847e30e7d1899247c3720c7cee74cc009ed78e4b359f9cc4a',
}
# Include the classical widths of the D35/34 donors as well as the full parents.
CLASSICAL = {56518, 320570, 320595}


def fmt(name):
    name = name.lower()
    return 'zstd' if name.endswith(('.kmb.zst', '.kmb.zstd')) else 'kmb' if name.endswith('.kmb') else None


@contextmanager
def tape(raw, kind):
    if kind == 'zstd':
        with zstd.ZstdDecompressor(max_window_size=1 << 31).stream_reader(raw, closefd=False) as reader:
            yield io.BufferedReader(reader, 128*1024)
    else:
        yield raw


def inspect(raw, kind):
    with tape(raw, kind) as f:
        header = f.read(40)
        if len(header) != 40 or header[:16] != MAGIC:
            return None
        version, q, bits, nregs, ops = struct.unpack('<4IQ', header[16:])
        if q != 889 or bits not in CLASSICAL or version != 2 or ops < 1_000_000:
            return None
        h = hashlib.sha256(header)
        for block in iter(lambda: f.read(4*1024*1024), b''):
            h.update(block)
        digest = h.hexdigest()
        return dict(sha256=digest, parent_or_donor=digest in HASHES, qubits=q, bits=bits,
                    instructions=ops, registers=nregs)


def scan(roots):
    report = {'roots': [str(p) for p in roots], 'raw_or_compressed_headers': 0,
              'zip_central_directories': 0, 'zip_member_headers': 0, 'matching_dimensions': [], 'read_errors': []}
    for root in roots:
        for parent, dirs, files in os.walk(root):
            dirs[:] = [d for d in dirs if d not in ('.git', '__pycache__', 'node_modules', 'zig-cache', 'zig-local')]
            for name in files:
                path = Path(parent)/name
                kind = fmt(name)
                try:
                    if kind:
                        report['raw_or_compressed_headers'] += 1
                        with path.open('rb') as f:
                            value = inspect(f, kind)
                        if value:
                            report['matching_dimensions'].append(dict(path=str(path), **value))
                    elif path.suffix.lower() == '.zip':
                        report['zip_central_directories'] += 1
                        with zipfile.ZipFile(path) as archive:
                            for item in archive.infolist():
                                inner = fmt(item.filename)
                                if not inner or item.file_size < 1000:
                                    continue
                                report['zip_member_headers'] += 1
                                with archive.open(item) as f:
                                    value = inspect(f, inner)
                                if value:
                                    report['matching_dimensions'].append(dict(path=str(path), zip_member=item.filename, **value))
                except (OSError, ValueError, RuntimeError, zipfile.BadZipFile, zstd.ZstdError) as exc:
                    report['read_errors'].append(dict(path=str(path), error=str(exc)))
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('out', type=Path)
    p.add_argument('roots', type=Path, nargs='+')
    a = p.parse_args()
    data = scan(a.roots)
    a.out.write_text(json.dumps(data, indent=2, ensure_ascii=False)+'\n', encoding='utf-8')
    print({k: len(v) if isinstance(v, list) else v for k,v in data.items()})
    print('exact SHA matches:', [m['sha256'] for m in data['matching_dimensions'] if m['parent_or_donor']])
