#!/usr/bin/env python3
"""Generate concrete Lean checker inputs from the byte-pinned normalized phase schedules.
Only the phase macro is covered, not seed transport or entire DQI.
Original builder Syed Asad Ali (Apache-2.0), derived from #585.
"""
import hashlib,json,struct,sys
from pathlib import Path
P=Path(__file__).resolve().parent
PLANS={
6:[2,3,4,5,-4,-3,-2,6,7,8,9,10,-9,-8,-7,-6,11,12,13,14,-13,-12,-11,15,16,17,-16,-15,18,19,-18,20,0,-20,-19,-17,-14,-10,-5],
7:[2,3,4,5,6,-5,-4,-3,-2,7,8,9,10,11,-10,-9,-8,-7,12,13,14,15,16,-15,-14,-13,-12,17,18,19,20,0,-20,-19,-18,-17,-16,-11,-6],
8:[2,3,4,5,6,-5,-4,-3,-2,7,8,9,10,11,-10,-9,-8,-7,12,13,14,15,-14,-13,-12,16,17,18,19,20,0,-20,-19,-18,-17,-16,-15,-11,-6]}
HASHES={
6:'6a452783c7ee0bb5b67052e20853ab0777e0216d9f3e99b0efd89fe75bdbf95f',
7:'5dbe7aa99a32294fff009cb50f0d829b6a10a3a47d8df6ff480c13159285c298',
8:'d0345ed2044092539050f13e88b8839df03171ade824f18d46c22ce72d19591f'}
SCRATCH=693840
def phase22(s):
    W=list(range(22)); C=list(range(22,22+s)); rows=[]
    def emit(op,a=0,b=0,t=0,bit=0,c=0):rows.append((op,a,b,t,bit,c))
    def rec(terms,free,plan,depth):
        n=len(terms)
        if n==2:emit(32,*terms);return
        if n==3:emit(48,*terms);return
        if plan is None:plan=list(range(2,n-1))+[0]+list(range(-(n-2),-1))
        live={1:terms[0]};free=sorted(free)
        for a in plan:
            if a>0:
                t=free.pop(0);emit(49,live[a-1],terms[a-1],t);live[a]=t
            elif a<0:
                j=-a;w=live.pop(j);i=max(x for x in live if x<j);coin=SCRATCH+depth
                emit(80,w,bit=coin);free.append(w);free.sort();emit(129,c=coin)
                rec([live[i]]+terms[i:j],free.copy(),None,depth+1);emit(1)
            elif n-1 in live:emit(32,live[n-1],terms[-1])
            else:emit(48,live[n-2],*terms[-2:])
        assert list(live)==[1]
    for w in W:emit(17,w)
    rec(W,C,PLANS[s],0)
    for w in W[::-1]:emit(17,w)
    assert hashlib.sha256(json.dumps(rows,separators=(',',':')).encode()).hexdigest()==HASHES[s]
    return rows
def concrete():
    src=(P/'Loan.lean').read_text()
    for s,paid,hmr in ((6,53,27),(7,52,28),(8,51,27)):
        rows=phase22(s)
        assert rows[:22]==[(17,w,0,0,0,0) for w in range(22)]
        assert rows[-22:]==[(17,w,0,0,0,0) for w in reversed(range(22))]
        gates=[]
        for op,a,b,t,m,c in rows[22:-22]:
            if op==80:b=m-SCRATCH
            if op==129:a=c-SCRATCH
            gates.append(f'⟨{op},{a},{b},{t}⟩')
        src+=f'\ndef phase{s} : List Loan.Gate := ['+','.join(gates)+']\n'
        src+=f'theorem exact{s} : Loan.check {s} phase{s} {paid} {hmr} = true := by decide\n#print axioms exact{s}\n'
        print('normalized macro',s,len(rows),HASHES[s])
    (P/'Concrete.lean').write_text(src)
def kmb(rows,s,path):
    # Native columnar KMB v2; only the three small phase macros.
    cols=[bytearray() for _ in range(12)]
    for o,a,b,t,m,c in rows:
        cols[1].append(o);arity=(o>>4)&3
        for k,v in zip({0:(),1:(7,),2:(5,6),3:(2,3,4)}[arity],(a,b,t)):cols[k]+=struct.pack('<I',v)
        if o&64:cols[8]+=struct.pack('<I',m-SCRATCH)
        if o&128:cols[9]+=struct.pack('<I',c-SCRATCH)
    cols[11]=bytearray(8)
    bits=1+max([m-SCRATCH for o,a,b,t,m,c in rows if o&64]+[c-SCRATCH for o,a,b,t,m,c in rows if o&128])
    head=struct.pack('<16s4I9Q',bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf'),2,22+s,bits,0,len(cols[1]),len(cols[2])//4,len(cols[5])//4,len(cols[7])//4,len(cols[8])//4,len(cols[9])//4,0,0,0)
    path.write_bytes(head+b''.join(struct.pack('<QQ',i,len(cols[i]))+cols[i] for i in range(1,12)))
def native():
    import kickmix as km
    import numpy as np
    from importlib.metadata import version
    assert version('kickmix')=='1.0.0'
    rng=np.random.default_rng(20261206)
    for s in (6,7,8):
        p=P/f'phase{s}.kmb';kmb(phase22(s),s,p)
        c=km.Circuit.from_file(p,format='kmb'); assert c.num_qubits==22+s
        q=km.array([km.q(i) for i in range(22+s)])
        data=np.zeros((22+s,1024),dtype=bool)
        data[:22,24:]=rng.integers(0,2,(22,1000),dtype=np.uint8).astype(bool)
        for j in range(22):data[j,1+j]=True
        sim=km.Simulator(batch_size=1024,seed=20261206+s,counting_operations=True)
        sim.use_same_registers_as(c);sim.write_across_shots(q,data);sim.do(c)
        got=sim.read_across_shots(q);p0=sim.read_phase_flipped_across_shots()
        assert np.array_equal(got,data) and np.array_equal(p0,~data[:22].any(axis=0))
        print('native phase macro PASS',s,1024,int(sim.operation_statistics().num_toffoli_like))
if __name__=='__main__':
    concrete()
    if '--native' in sys.argv:native()
