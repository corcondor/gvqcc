"""Minimal native rerun for paired E vs zero-E phase on fixed samples."""
import sys,hashlib,json,mmap,tempfile
from pathlib import Path
import numpy as np
import kickmix as km
from full_check import header,chunks,v
from bridge import bm,conv,E,inv,mul,eval_poly
p=Path(sys.argv[1]);n=64;seed=202611290418
sp=v.ProblemSpecDQI.benchmark_instance()
tabs=v.FieldTables(km.GF2Field(12))
s,e,ph=v.sample_shots(sp,tabs,np.random.default_rng(seed),n,np.eye(36)[17])
basis=np.zeros_like(e)
for i,row in enumerate(s):
    R=bm(list(map(int,row)))[::-1]
    A=conv(R,list(map(int,row)))[:17]
    idx=next(j for j,x in enumerate(E) if eval_poly(R,inv(x))==0)
    z=inv(E[idx])
    d=eval_poly([R[j] if j&1 else 0 for j in range(1,len(R))],z)
    value=mul(eval_poly(A,z),inv(d))
    assert value
    basis[i,idx]=value&-value
basis_ph=np.ones_like(ph)
markers=(3131123,3131124,776563051,776565900,776566000,799029284,808534362,867974972)
block=8_000_000
out=[]; phase_paired=[]
with p.open('rb') as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mm,tempfile.TemporaryDirectory() as td:
    q,b,regs,ext,ps=header(mm); last=ps[1][1]
    ss=[x-(1<<31) for i in range(70) for x in regs['S'+str(i)]]
    ee=[x for i in range(4095) for x in regs['E'+str(i)]]
    sr=km.array([km.q(i) for i in ss]);er=km.array([km.b(i) for i in ee]);qr=km.array([km.q(i) for i in range(q)])
    sq=v.to_bits(s,12); eb=v.to_bits(e,12); ez=v.to_bits(basis,12)
    bounds=sorted(set(range(block,last,block))|set(markers)|{last})
    rounds=(seed+1,seed+2)
    sims=[km.Simulator(batch_size=n,seed=coin,debug_print=False) for coin in rounds for _ in range(2)]
    for ii,(cut,part) in enumerate(zip(bounds,chunks(mm,q,b,regs,ext,ps,Path(td)/'slice.kmb',block=block,cuts=markers),strict=True)):
        c=km.Circuit.from_file(str(part))
        if ii==0:
            for sm,y in zip(sims,[eb,ez]*len(rounds),strict=True):
                sm.use_same_registers_as(c);sm.write_across_shots(sr,sq);sm.write_across_shots(er,y)
        for sm in sims:sm.do(c)
        if cut in markers or cut==last:
            for i,coin in enumerate(rounds):
                sa,sz=sims[2*i:2*i+2]
                a,z=sa.read_phase_flipped_across_shots(),sz.read_phase_flipped_across_shots()
                qa,qz=sa.read_across_shots(qr),sz.read_across_shots(qr)
                dv=(qa!=qz).any(axis=0)
                guards=km.array([km.b(692730)])
                gg=[int(sm.read_across_shots(guards).sum()) for sm in (sa,sz)]
                out.append(dict(coin=coin,cut=cut,guard_word_popcounts=gg,absolute=int((a^ph).sum()),basis_phase_errors=int((z^basis_ph).sum()),
                                relative=int((a^z^ph^basis_ph).sum()),different_qubits=int(dv.sum())))
        if ii%15==0:print(cut,file=sys.stderr,flush=True)
        del c
    final=[]
    ar=km.array([km.q(i) for i in sorted(set(range(q))-set(ss))])
    for i,sa in enumerate(sims):
        assert np.array_equal(sa.read_across_shots(er),[eb,ez][i%2])
        rest=sa.read_across_shots(sr)
        bad=(rest!=sq).any(axis=0);dirty=sa.read_across_shots(ar).any(axis=0)
        final.append(dict(coin=rounds[i//2],mask=['normal','one_physical_bit'][i%2],
            value_errors=int(bad.sum()),dirty=int(dirty.sum()),
            normalized_wrong_phase=int((sa.read_phase_flipped_across_shots()^[ph,basis_ph][i%2]).sum()),
            syndrome_sha256=hashlib.sha256(np.packbits(rest,axis=1)).hexdigest()))
with p.open('rb') as f:sha=hashlib.file_digest(f,'sha256').hexdigest()
print(json.dumps(dict(seed=seed,shots=n,sha256=sha,final=final,cuts=out),indent=2))
