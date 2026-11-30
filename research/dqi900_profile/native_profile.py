"""Exact complete-KMB cost profile, preserving the earlier Native fixture/RNG."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
import hashlib,importlib.util,json,subprocess,sys
import numpy as np
ROOT=Path(__file__).resolve().parent;SHARED=ROOT.parent/'dqi900_score'
spec=importlib.util.spec_from_file_location('native_profile_shared',SHARED/'native_compare.py');native=importlib.util.module_from_spec(spec);spec.loader.exec_module(native)

def main():
    out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
    subprocess.run([sys.executable,str(SHARED/'acquire.py'),str(out)],check=True)
    subprocess.run(['g++','-O3','-std=c++17',str(SHARED/'chunk_native.cpp'),'-o',str(out/'chunk_native')],check=True)
    subprocess.run(['g++','-O3','-std=c++17',str(ROOT/'paid_patterns.cpp'),'-o',str(out/'patterns')],check=True)
    subprocess.run([str(out/'patterns'),str(out/'source.kmb'),str(out/'paid_patterns.json')],check=True)
    S,M,P,groups,_=native.fixtures(out);h=hashlib.sha256();h.update(S.tobytes());h.update(M.tobytes());h.update(P.tobytes());assert h.hexdigest()=='c1613e66a404240a921c848d0964b6af307cac930ccc5ec5b01256b86f06e0b4'
    # Use the exact existing 2M-piece transport. Do not change circuit, gates,
    # batch size, measurement order, or scope-latching behavior for profiling.
    previous=np.zeros(len(P),dtype=np.int64);counts={};rows=[];deltas=[]
    def measured(sim,piece):
        nonlocal previous,counts
        values=np.fromiter((sim.operation_statistics(i).num_toffoli_like for i in range(len(P))),dtype=np.int64,count=len(P));delta=values-previous;assert (delta>=0).all();previous=values
        current=dict(sim.operation_statistics().items());changes={str(k):int(v-counts.get(k,0)) for k,v in current.items() if v!=counts.get(k,0)};counts=current
        lo=(piece-1)*2000000;hi=min(piece*2000000,495745960)
        row=dict(start=lo,end=hi,ordinary_paid_sum=int(delta[:2048].sum()),ordinary_mean_paid=float(delta[:2048].mean()),all_paid_sum=int(delta.sum()),native_operation_counts_all_shots=changes)
        rows.append(row);deltas.append(delta)
        if row['ordinary_paid_sum']:print(json.dumps(row),flush=True)
    receipt,q,phase,paid=native.run(out/'source.kmb',out,'profile_native',S,M,P,groups,on_piece=measured)
    assert receipt['ordinary_paid_sum']==647410766
    assert receipt['all_original_classical_bits_sha256']=='553430c8dc00f7fcd5e03babda8165bcc39bbd81d44b28ce33a524f83b9113da'
    assert receipt['ordinary_value_errors']==receipt['ordinary_phase_errors']==receipt['ordinary_dirty_errors']==0
    assert np.array_equal(np.sum(deltas,axis=0),paid)
    result=dict(raw_sha256=receipt['raw_sha256'],source_operations=495745960,width=900,shots=len(P),ordinary_shots=2048,ordinary_mean_paid=receipt['ordinary_mean_paid'],ordinary_paid_sum=receipt['ordinary_paid_sum'],fixture_sha256=h.hexdigest(),input_seed=2026113007,measurement_seed=2026113009,source_unchanged=True,not_a_new_candidate=True,semantic_stage_labels_verified=False,bins=rows)
    (out/'runtime_profile.json').write_text(json.dumps(result,indent=2)+'\n');np.savez_compressed(out/'paid_per_piece.npz',paid=np.stack(deltas))
    print(json.dumps(dict(top_bins=sorted(rows,key=lambda x:x['ordinary_paid_sum'],reverse=True)[:10],ordinary_total=receipt['ordinary_mean_paid'])),flush=True)

if __name__=='__main__':main()
