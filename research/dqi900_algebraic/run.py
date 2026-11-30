"""Build an actual complete candidate and replay the same 3360 Native inputs."""
from pathlib import Path
import hashlib,importlib.util,json,subprocess,sys,zstandard
import numpy as np
ROOT=Path(__file__).resolve().parent;SHARED=ROOT.parent/'dqi900_score'
spec=importlib.util.spec_from_file_location('shared_native',SHARED/'native_compare.py');native=importlib.util.module_from_spec(spec);spec.loader.exec_module(native)
def main():
    out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
    for src,exe in [(ROOT/'algebraic.cpp','algebraic'),(ROOT/'apply.cpp','apply'),(SHARED/'chunk_native.cpp','chunk_native')]:
        subprocess.run(['g++','-O3','-std=c++17',str(src),'-o',str(out/exe)],check=True)
    subprocess.run([str(out/'algebraic'),'selftest',str(ROOT/'elliptic_seeds.txt')],check=True)
    subprocess.run([sys.executable,str(SHARED/'acquire.py'),str(out)],check=True)
    subprocess.run([str(out/'algebraic'),str(out/'source.kmb'),str(ROOT/'elliptic_seeds.txt'),str(out/'patches.bin'),str(out/'algebraic.json')],check=True)
    with (out/'candidate_static.json').open('wb') as f:
        subprocess.run([str(out/'apply'),str(out/'source.kmb'),str(out/'patches.bin'),str(out/'candidate.kmb')],stdout=f,check=True)
    print((out/'algebraic.json').read_text(),flush=True);print((out/'candidate_static.json').read_text(),flush=True)
    ref=out/'reference';ref.mkdir(exist_ok=True)
    subprocess.run(['gh','run','download','46381953148','--repo','corcondor/gvqcc','--name','dqi900-paid-profile','--dir',str(ref)],check=True)
    S,M,P,groups,_=native.fixtures(out);h=hashlib.sha256();h.update(S.tobytes());h.update(M.tobytes());h.update(P.tobytes());assert h.hexdigest()=='c1613e66a404240a921c848d0964b6af307cac930ccc5ec5b01256b86f06e0b4'
    br=json.loads((ref/'profile_native.json').read_text());b=np.load(ref/'profile_native.npz')
    cr,q,phase,paid=native.run(out/'candidate.kmb',out,'candidate_native',S,M,P,groups)
    assert np.array_equal(q,b['q']) and np.array_equal(phase,b['phase'])
    assert cr['all_original_classical_bits_sha256']==br['all_original_classical_bits_sha256']
    assert (paid<=b['paid']).all()
    result=dict(source_raw_sha256=br['raw_sha256'],candidate_raw_sha256=cr['raw_sha256'],width=900,
        fixture_sha256=h.hexdigest(),shots=len(P),ordinary_shots=2048,ordinary_mean_paid_before=br['ordinary_mean_paid'],ordinary_mean_paid_after=cr['ordinary_mean_paid'],
        ordinary_paid_saved=int((b['paid'][:2048]-paid[:2048]).sum()),all_paid_saved=int((b['paid']-paid).sum()),all_values_and_phases_equal=True,all_original_classical_bits_equal=True,
        HMR_draws_and_scope_boundaries_preserved=True,target300k_met=cr['ordinary_mean_paid']<=300000,
        known_errors_repaired=False,adopted=False,official_score_updated=False,lean_kernel_verified=False)
    (out/'comparison.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result),flush=True)
    with (out/'candidate.kmb').open('rb') as a,(out/'candidate.kmb.zst').open('wb') as b:
        zstandard.ZstdCompressor(level=3).copy_stream(a,b)
    (out/'candidate_compressed_sha256.txt').write_text(native.sha(out/'candidate.kmb.zst')+'\n')
if __name__=='__main__':main()
