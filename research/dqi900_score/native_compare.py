"""Same-input, whole-900Q-circuit Native replay in bounded KMB pieces.

Every logical source operation is preserved by the transport except the
asserted candidate patches. Scope latch bits bridge piece boundaries.
"""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
import gc,hashlib,importlib.util,io,json,struct,subprocess,sys,time,urllib.request,zipfile
import numpy as np
import kickmix as km

ROOT=Path(__file__).resolve().parent
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def fetch(url,path,pin):
    with urllib.request.urlopen(url) as src,path.open('wb') as dst:
        import shutil;shutil.copyfileobj(src,dst)
    assert sha(path)==pin

def fixtures(out):
    m=json.loads((ROOT/'inputs.json').read_text())
    p=out/'verifier.py';fetch(m['verifier_url'],p,m['verifier_sha256'])
    spec=importlib.util.spec_from_file_location('dqi_verifier_pinned',p);v=importlib.util.module_from_spec(spec);sys.modules[spec.name]=v;spec.loader.exec_module(v)
    field=km.GF2Field(12);tables=v.FieldTables(field);problem=v.ProblemSpecDQI.benchmark_instance(num_shots=2048)
    rng=np.random.default_rng(2026113007);S=[];M=[];P=[];groups=[];offset=0
    for i in range(4):
        s,m,p=v.sample_shots(problem,tables,rng,512)
        S.append(v.to_bits(s,12));M.append(v.to_bits(m,12));P.append(p)
        groups.append(dict(name='ordinary_'+str(i),start=offset,end=offset+512,shots=512));offset+=512
    p=out/'captured.zip';manifest=json.loads((ROOT/'inputs.json').read_text());fetch(manifest['panels_url'],p,manifest['panels_sha256'])
    with zipfile.ZipFile(p) as z:
        for name in ['panel0.bin','batch165_panel.bin','panel4.bin','zero_panel.bin']:
            raw=z.read(name);one,kind,n,seed=struct.unpack_from('<IIIQ',raw);assert one==1
            at=20
            def take(words):
                nonlocal at
                a=np.unpackbits(np.frombuffer(raw,dtype=np.uint8,count=words*64,offset=at).reshape(words,64),axis=1,bitorder='little')[:,:n].astype(bool);at+=words*64;return a
            S.append(take(840));M.append(take(49140));P.append(take(1)[0]);assert at==len(raw)
            groups.append(dict(name=name,start=offset,end=offset+n,shots=n,input_sha256=hashlib.sha256(raw).hexdigest()));offset+=n
    return np.concatenate(S,axis=1),np.concatenate(M,axis=1),np.concatenate(P),groups,v

def registers(path):
    regs=[]
    with path.open('rb') as f:
        head=f.read(104);version,Q,B,R,*counts=struct.unpack_from('<4I9Q',head,16)
        while len(regs)<R:
            tag,n=struct.unpack('<QQ',f.read(16));assert tag==0;data=f.read(n)
            nl,nn=struct.unpack_from('<II',data);name=data[8:8+nl].decode();ids=[x&0x7fffffff for x in struct.unpack_from('<'+'I'*nn,data,8+nl)]
            regs.append((name,ids))
    qids=[i for n,ids in sorted((r for r in regs if r[0].startswith('S')),key=lambda r:int(r[0][1:])) for i in ids]
    bids=[i for n,ids in sorted((r for r in regs if r[0].startswith('E')),key=lambda r:int(r[0][1:])) for i in ids]
    assert len(qids)==840 and len(bids)==49140 and Q==900
    return Q,B,counts,qids,bids

def exact(f,n):
    b=f.read(n);assert len(b)==n,(len(b),n);return b

def run(path,out,label,S,M,P,groups,logical_B=None,on_piece=None):
    Q,B,counts,qids,bids=registers(path);N=len(P);seed=2026113009
    qs=km.array([km.q(i) for i in qids]);bs=km.array([km.b(i) for i in bids]);allq=km.array([km.q(i) for i in range(Q)])
    sim=km.Simulator(batch_size=N,seed=seed,counting_operations=True,debug_print=False)
    start=time.monotonic();pieces=0
    with (out/(label+'_emitter.log')).open('wb') as log:
        proc=subprocess.Popen([str(out/'chunk_native'),str(path),'2000000'],stdout=subprocess.PIPE,stderr=log)
        try:
            while True:
                n=struct.unpack('<Q',exact(proc.stdout,8))[0]
                if not n:break
                c=km.Circuit.from_file(io.BytesIO(exact(proc.stdout,n)),format='kmb')
                if pieces==0:sim.use_same_registers_as(c);sim.write_across_shots(qs,S);sim.write_across_shots(bs,M)
                sim.do(c);del c;gc.collect();pieces+=1
                if on_piece is not None:on_piece(sim,pieces)
                if pieces%25==0:print(json.dumps(dict(label=label,pieces=pieces,seconds=time.monotonic()-start)),flush=True)
            assert proc.wait()==0
        except BaseException:proc.kill();raise
    q=sim.read_across_shots(allq);mask=sim.read_across_shots(bs);phase=sim.read_phase_flipped_across_shots()
    paid=np.array([int(sim.operation_statistics(i).num_toffoli_like) for i in range(N)],dtype=np.int64)
    private=sorted(set(range(Q))-set(qids));value=(q[qids]!=S).any(axis=0);dirty=q[private].any(axis=0);maskerror=(mask!=M).any(axis=0);pe=phase!=P
    bh=hashlib.sha256()
    if logical_B is None:logical_B=json.loads((ROOT/'inputs.json').read_text())['source']['classical_bits']
    assert B>=logical_B
    for b0 in range(0,logical_B,8192):bh.update(np.packbits(sim.read_across_shots(km.array([km.b(i) for i in range(b0,min(logical_B,b0+8192))])),axis=1,bitorder='little').tobytes())
    extra_clean=True
    if B>logical_B:extra_clean=not sim.read_across_shots(km.array([km.b(i) for i in range(logical_B,B)])).any()
    assert extra_clean
    rows=[]
    for g in groups:
        a=slice(g['start'],g['end']);rows.append(dict(**g,paid_sum=int(paid[a].sum()),mean_paid=float(paid[a].mean()),value_errors=int(value[a].sum()),phase_errors=int(pe[a].sum()),dirty_errors=int(dirty[a].sum()),mask_errors=int(maskerror[a].sum())))
    receipt=dict(label=label,raw_sha256=sha(path),width=Q,operations=counts[0],static_paid=counts[1],seed=seed,shots=N,groups=rows,
        ordinary_paid_sum=int(paid[:2048].sum()),ordinary_mean_paid=float(paid[:2048].mean()),ordinary_value_errors=int(value[:2048].sum()),ordinary_phase_errors=int(pe[:2048].sum()),ordinary_dirty_errors=int(dirty[:2048].sum()),
        all_original_classical_bits_sha256=bh.hexdigest(),extra_classical_bits_clean=bool(extra_clean),seconds=time.monotonic()-start,pieces=pieces)
    (out/(label+'.json')).write_text(json.dumps(receipt,indent=2)+'\n')
    np.savez_compressed(out/(label+'.npz'),q=q,phase=phase,paid=paid,value_errors=value,phase_errors=pe,dirty_errors=dirty,mask_errors=maskerror)
    return receipt,q,phase,paid

def main():
    out=Path(sys.argv[1]);S,M,P,groups,v=fixtures(out);h=hashlib.sha256();h.update(S.tobytes());h.update(M.tobytes());h.update(P.tobytes())
    fixture_sha=h.hexdigest();subprocess.run(['g++','-O3','-std=c++17',str(ROOT/'chunk_native.cpp'),'-o',str(out/'chunk_native')],check=True)
    reference=out/'coupled_reference.kmb'
    coupled=reference.is_file()
    base=run(reference if coupled else out/'source.kmb',out,'source_native',S,M,P,groups)
    candidate=run(out/'candidate.kmb',out,'candidate_native',S,M,P,groups)
    br,bq,bp,bt=base;cr,cq,cp,ct=candidate
    assert np.array_equal(bq,cq) and np.array_equal(bp,cp)
    assert br['all_original_classical_bits_sha256']==cr['all_original_classical_bits_sha256']
    assert (ct<=bt).all()
    errors=cr['ordinary_value_errors']+cr['ordinary_phase_errors'];eps=v.clopper_pearson_upper_bound(errors,2048)
    overhead=v.repetition_overhead(eps);before=overhead*900**2*br['ordinary_mean_paid'];after=overhead*900**2*cr['ordinary_mean_paid']
    result=dict(scope='Whole physical reference and candidate; common explicitly seeded official-distribution 2048 plus captured1312; not official default102400 or a competition submission',
        original_source_raw_sha256=sha(out/'source.kmb'),reference_raw_sha256=sha(reference if coupled else out/'source.kmb'),
        hmr_rng_coupling='For every certified product erasure, the reference keeps the original CCX then measures its provably zero target and clears the extra bit. The candidate measures the product and pays its conditional CZ. Both consume the same extra fair coin. All original HMR draws are aligned.' if coupled else 'No extra measurements; identical original random sequence',
        fixture_sha256=fixture_sha,shots=3360,ordinary_shots=2048,common_input_seed=2026113007,common_measurement_seed=2026113009,
        raw_values_and_phase_equal=True,all_original_classical_bits_equal=True,all_lanes_paid_nonincrease=True,
        ordinary_mean_paid_before=br['ordinary_mean_paid'],ordinary_mean_paid_after=cr['ordinary_mean_paid'],ordinary_paid_saved=int((bt[:2048]-ct[:2048]).sum()),
        all_paid_saved=int((bt-ct).sum()),improved_lanes=int((ct<bt).sum()),target300k_met=cr['ordinary_mean_paid']<=300000,
        sample_eps_upper=eps,sample_DQI_cost_before=before,sample_DQI_cost_after=after,
        conditional_overall_score_multiplier=(before/after)**(1/3),official_score_updated=False,
        adopted=False,known_failure_repairs=False)
    (out/'comparison.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result),flush=True)

if __name__=='__main__':main()
