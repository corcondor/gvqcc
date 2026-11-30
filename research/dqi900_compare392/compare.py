"""Compare two already complete physical 900Q decoder binaries.

The 316070 C++ report and the 316118 Native report use different fixtures
and measurement streams. Only the new paired measurements rank these tapes.
No decoder, quantum gate, adoption, or submission is modified here.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
import hashlib,importlib.util,json,shutil,subprocess,sys,zstandard
import numpy as np

ROOT=Path(__file__).resolve().parent
SHARED=ROOT.parent/'dqi900_score'
spec=importlib.util.spec_from_file_location('shared_complete_native',SHARED/'native_compare.py')
native=importlib.util.module_from_spec(spec);spec.loader.exec_module(native)

PINS={
 'v3_392':dict(asset_id=810963235,compressed_sha256='8b03b4fd8af65301f94ecff7a902da18c5d7f72d7181938d447364b0cb2841b0',raw_sha256='233ab1f8696576cc77e1d5cf56e1a78ac491cb8250c364c65bf45ef48a1be432',operations=495745960,bits=897811),
 'joint32_delta':dict(asset_id=811233740,compressed_sha256='597ad2649bc4fd0b82c15a239857ae9fce28b018b1d4b4c85013042874e2fa40',raw_sha256='4c34ec7bc4bb4785dc364c28dee4a70067bb159797781660e42bf2564fbf395c',operations=496023748,bits=322907),
}

def acquire(out):
    for name,pin in PINS.items():
        compressed=out/(name+'.kmb.zst');raw=out/(name+'.kmb')
        with compressed.open('wb') as f:
            subprocess.run(['gh','api',f"repos/corcondor/gvqcc/releases/assets/{pin['asset_id']}",'-H','Accept: application/octet-stream'],stdout=f,check=True)
        assert native.sha(compressed)==pin['compressed_sha256']
        with compressed.open('rb') as src,raw.open('wb') as dst:zstandard.ZstdDecompressor().copy_stream(src,dst)
        assert native.sha(raw)==pin['raw_sha256']
        Q,B,counts,_,_=native.registers(raw)
        assert (Q,B,counts[0],counts[1])==(900,pin['bits'],pin['operations'],317958)
        print(json.dumps(dict(input=name,hash_verified=True,**pin)),flush=True)
    (out/'input_pins.json').write_text(json.dumps(PINS,indent=2)+'\n')

def main():
    out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True);acquire(out)
    S,M,P,groups,_=native.fixtures(out)
    fixture=hashlib.sha256(S.tobytes()+M.tobytes()+P.tobytes()).hexdigest()
    assert fixture=='c1613e66a404240a921c848d0964b6af307cac930ccc5ec5b01256b86f06e0b4'
    subprocess.run(['g++','-O3','-std=c++17',str(SHARED/'chunk_native.cpp'),'-o',str(out/'chunk_native')],check=True)
    results={}
    for name,pin in PINS.items():
        results[name]=native.run(out/(name+'.kmb'),out,name,S,M,P,groups,logical_B=pin['bits'])
    br,bq,bp,bt=results['v3_392'];cr,cq,cp,ct=results['joint32_delta']
    for row in [br,cr]:assert all(g['mask_errors']==0 for g in row['groups'])
    difference=ct-bt;ordinary=difference[:2048]
    with np.load(out/'v3_392.npz') as f:
        berror=f['value_errors']|f['phase_errors']|f['dirty_errors']|f['mask_errors']
    with np.load(out/'joint32_delta.npz') as f:
        cerror=f['value_errors']|f['phase_errors']|f['dirty_errors']|f['mask_errors']
    rows=[]
    for group in groups:
        a=slice(group['start'],group['end']);d=difference[a]
        rows.append(dict(**group,mean_paid_v3=float(bt[a].mean()),mean_paid_joint32=float(ct[a].mean()),
            paid_delta_joint32_minus_v3=int(d.sum()),improved_inputs=int((d<0).sum()),worsened_inputs=int((d>0).sum()),
            quantum_output_differences=int((bq[:,a]!=cq[:,a]).any(axis=0).sum()),raw_phase_differences=int((bp[a]!=cp[a]).sum()),
            union_errors_v3=int(berror[a].sum()),union_errors_joint32=int(cerror[a].sum())))
    result=dict(scope='Two independent complete raw-syndrome 900Q KMBs; common fixed official-source 2048 plus saved1312 inputs; native measurement seed2026113009; original same seed does not assert a gate-by-gate coin coupling between different decoders',
        fixture_sha256=fixture,distinct_inputs=3360,ordinary_inputs=2048,input_seed=2026113007,measurement_seed=2026113009,
        code_commit=os.environ.get('GITHUB_SHA'),groups=rows,
        ordinary_mean_v3=br['ordinary_mean_paid'],ordinary_mean_joint32=cr['ordinary_mean_paid'],
        ordinary_mean_difference=float(ordinary.mean()),ordinary_paid_difference=int(ordinary.sum()),
        ordinary_improved_inputs=int((ordinary<0).sum()),ordinary_worsened_inputs=int((ordinary>0).sum()),
        all_original_quantum_outputs_equal=bool(np.array_equal(bq,cq)),all_raw_phases_equal=bool(np.array_equal(bp,cp)),
        ordinary_union_errors_v3=int(berror[:2048].sum()),ordinary_union_errors_joint32=int(cerror[:2048].sum()),
        groups_new_errors=int((~berror&cerror).sum()),groups_removed_errors=int((berror&~cerror).sum()),
        private_classical_layouts_differ=True,private_classical_hashes_compared=False,
        target300k_met=bool(min(bt[:2048].mean(),ct[:2048].mean())<=300000),
        official102400_executed=False,official_score_updated=False,adopted=False,
        quoted316070_scope='Original PR370 C++ sampler512 and its measurement generator; not this Native mean. The 499667126-operation parent is not the compared 496023748-operation descendant.')
    (out/'comparison392.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result),flush=True)

if __name__=='__main__':main()
