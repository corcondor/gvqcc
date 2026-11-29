"""Validate pinned prerequisites; never substitute component tests for full runs.

This preflight is deliberately not a full-circuit evaluator. It records exactly
why the requested common-sample experiment cannot start on this host.
"""
import argparse
import datetime
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import shutil
import struct
import zstandard as zstd

ROOT=Path(__file__).resolve().parent
PINS=dict(adopted='429a1329a141c1bb65805d35aed4b3a5f1cf77e95e2655d1690d87c0aac675d0',
          fixed_e8bd03='d95cc9d16b3f3b8418d9e2c88ed3983c87750f2795ade5b43c36ff64cb60e7a6')

def inspect(path,expected):
    path=Path(path)
    if not path.is_file():return dict(path=str(path),available=False)
    with path.open('rb') as f:
        head=f.read(104);f.seek(0);digest=hashlib.file_digest(f,'sha256').hexdigest()
    valid=head[:16]==bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf')
    if not valid:return dict(path=str(path),available=True,raw_kmb=False,sha256=digest,expected=expected,verified=False)
    version,q,b,n=struct.unpack_from('<4I',head,16)
    return dict(path=str(path),available=True,raw_kmb=True,sha256=digest,expected=expected,
                verified=digest==expected and version==2 and q<=900,qubits=q,bits=b,registers=n)

def main():
    p=argparse.ArgumentParser();p.add_argument('--adopted',default=str(ROOT/'full/adopted.kmb'))
    p.add_argument('--fixed',default=str(ROOT/'full/joint24.kmb'))
    p.add_argument('--candidate');p.add_argument('--candidate-sha256');a=p.parse_args()
    inputs=dict(adopted=inspect(a.adopted,PINS['adopted']),fixed_e8bd03=inspect(a.fixed,PINS['fixed_e8bd03']))
    if a.candidate:
        if not a.candidate_sha256:p.error('--candidate requires --candidate-sha256')
        inputs['new_candidate']=inspect(a.candidate,a.candidate_sha256)
    compressed=Path.home()/'Downloads/GVQCC_Gray128_Reciprocal_ADOPTED_CANDIDATE.kmb.zst'
    compressed_info=dict(path=str(compressed),available=compressed.is_file())
    if compressed.is_file():
        h=hashlib.sha256();nbytes=0
        with compressed.open('rb') as f,zstd.ZstdDecompressor().stream_reader(f) as reader:
            while block:=reader.read(4*1024*1024):h.update(block);nbytes+=len(block)
        compressed_info.update(raw_sha256=h.hexdigest(),raw_bytes=nbytes,
            verified=h.hexdigest()==PINS['adopted'],mode='streaming decompression, no expanded file written')
    fixture_dir=Path.home()/'.openclaw/gvqcc-probabilistic-20261129/inputs/toeplitz32/panels'
    fixtures=[]
    for name in ('panel0.bin','panel4.bin','zero_panel.bin','batch165_panel.bin'):
        path=fixture_dir/name
        if path.is_file():
            with path.open('rb') as f:
                header=f.read(20);f.seek(0);h=hashlib.file_digest(f,'sha256').hexdigest()
            v,kind,shots,seed=struct.unpack('<IIIQ',header)
            fixtures.append(dict(path=str(path),sha256=h,format_version=v,kind=kind,shots=shots,hmr_seed=seed))
    blockers=[]
    for name,row in inputs.items():
        if not row.get('verified'):blockers.append(f'{name}: no verified raw KMB')
    if not a.candidate:blockers.append('new_candidate: no full-circuit candidate emitted')
    free=shutil.disk_usage(ROOT).free
    # Original adopted raw file alone is 3,828,550,058 bytes.
    if free<3828550058:blockers.append('free disk below size of adopted raw KMB alone')
    bound={}
    for k in (24,28,32,36,40,48,56):
        f=Fraction(102400,2**k)
        bound[str(k)]=dict(per_eligible_nonzero_query=f'1/{2**k}',
             union_upper_bound_102400=float(f),exact_union_bound=str(f))
    result=dict(updated_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        fixed_commit='e8bd03bfe1a10ecccb313aa3aa94f0380ead8b43',inputs=inputs,
        adopted_compressed=compressed_info,available_saved_fixtures=fixtures,free_disk_bytes=free,
        completed_full_comparison=False,blockers=blockers,
        required_panels=['original ordinary512 fixture','official-source common seed 20261129 / 2048',
                         'original dense144 / zero144 / batch165-512 fixtures','common reference-distribution 102400 if feasible'],
        pairing_requirements=['same input bits and public masks, recorded SHA256',
           'same simulator seed recorded separately from input seed',
           'raw phase recorded independently of restoration',
           'official phase errors exclude value-error lanes',
           'all ancillas and public masks checked',
           'paid compared per lane and on identical denominators'],
        bounds=bound,guard_assumptions=['one eligible nonzero query per shot for this union bound',
            'fresh seed independent of the queried nonzero state, conditional on prior history'],
        official_score_claimed=False)
    (ROOT/'full_comparison_status.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
