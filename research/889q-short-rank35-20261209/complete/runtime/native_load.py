"""Run the pinned upstream evaluator, using a bounded canonical SHA check.

The native circuit is reserialized once and compared byte-for-byte to the input,
whose SHA-256 is streamed. Sampler, simulator and scoring are upstream code.
"""
import argparse
from contextlib import contextmanager
import importlib.util
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import kickmix as km
import numpy as np

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('tape', type=Path)
parser.add_argument('official', type=Path)
parser.add_argument('output', type=Path)
parser.add_argument('--workers', type=int, default=2)
parser.add_argument('--salt', choices=['default', 'notebook', 'both', 'fresh', 'all1'], default='both')
parser.add_argument('--shot-counts', action='store_true', help='Record individual native paid counts in each completed batch.')
parser.add_argument('--resume', action='store_true', help='Reuse completed batches with identical SHA-derived task seeds.')
parser.add_argument('--expected-sha',required=True)
args=parser.parse_args()
args.official=args.official.resolve()
if hashlib.sha256(args.official.read_bytes()).hexdigest() != 'f14274bc0943fb9769ddb01131be6063191a15009fe1caf1d4bdd9fd25194e65':
    raise ValueError('unexpected verifier digest')
args.output.mkdir(exist_ok=True, parents=True)
spec = importlib.util.spec_from_file_location('gvq_official_checked', args.official)
official = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = official
spec.loader.exec_module(official)

# FIFO comparison checks native reserialization while hashlib reads the original
# file in bounded blocks. The same circuit object is reused for all salts.
@contextmanager
def raw_source():
    if args.tape.suffix != '.zst':
        with args.tape.open('rb') as stream:
            yield stream
        return
    with subprocess.Popen(['zstd','-dc','--',args.tape], stdout=subprocess.PIPE) as child:
        yield child.stdout
        if child.wait() != 0:
            raise ValueError('KMB decompression failed')

print('loading native KMB', flush=True, file=sys.stderr)
with raw_source() as source:
    raw_hash = hashlib.file_digest(source,'sha256').hexdigest()
if raw_hash != args.expected_sha:
    raise ValueError('unexpected whole KMB hash')
if args.tape.suffix == '.zst':
    with tempfile.TemporaryDirectory() as td:
        fifo=Path(td)/'input.kmb'
        os.mkfifo(fifo,0o600)
        # zstd opens the FIFO on its own side; the native reader opens the peer.
        with subprocess.Popen(['zstd','-dqf','-o',fifo,'--',args.tape]) as writer:
            circuit=km.Circuit.from_file(fifo,format='kmb')
            if writer.wait() != 0:
                raise ValueError('KMB decompressor did not finish')
else:
    circuit = km.Circuit.from_file(args.tape,format='kmb')
with tempfile.TemporaryDirectory() as td, raw_source() as source:
    fifo = Path(td) / 'canonical.kmb'
    os.mkfifo(fifo, 0o600)
    with subprocess.Popen(['cmp','--','-',str(fifo)],stdin=source) as checked:
        circuit.to_file(fifo,format='kmb')
        if checked.wait():
            raise ValueError('Native canonical reserialization differs from input KMB')
def checked_sha(c):
    if c is not circuit:
        raise ValueError('Unexpected circuit object')
    return raw_hash
official._circuit_sha256 = checked_sha
print('native canonical KMB bytes equal input',raw_hash,flush=True,file=sys.stderr)
