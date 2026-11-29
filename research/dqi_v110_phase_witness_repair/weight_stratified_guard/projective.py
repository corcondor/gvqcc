"""Scale-tolerant contiguous word diagnostics, not a complete liveness proof."""
import json,mmap,tempfile,hashlib
from pathlib import Path
import numpy as np
import kickmix as km
from full_check import chunks,header,v
from bridge import H,H15,E,L,bm,conv,pmod,mul,inv,eval_poly,fir,extend,filtered_locator

def local_pair(S,B,w):
    K=(H if w==17 else H15)[::-1]
    R=filtered_locator(B,K[::-1],w)[::-1]
    assert R==bm(S)[::-1]
    A=conv(R,S)[:w]
    assert not any(conv(R,S)[w:len(S)])
    Q=conv(R,K)
    N=conv(Q,B)[:len(Q)-1]
    assert not any(conv(Q,B)[len(Q)-1:len(B)])
    return R,A,Q,N

def local_selftest():
    import random
    rng=random.Random(20261129)
    maxs=0
    for w in (15,17):
        h=H if w==17 else H15
        for i in range(128):
            ps=rng.sample(E,w)
            a=[rng.choice(E) for _ in ps];S=[]
            for j in range(70):
                val=0
                for x,e in zip(ps,a):val^=mul(e,E[(j+1)*L[x]%4095])
                S.append(val)
            delta=extend([rng.randrange(4096) for _ in h[:-1]],h,70)
            R,A,Q,N=local_pair(S,[x^y for x,y in zip(S,delta)],w)
            # Quotient-remainder identity uses monic-normalized modulus only.
            K=[mul(c,inv(h[0])) for c in h[::-1]]
            assert pmod(N,K)==pmod(conv(R,conv(h[::-1],delta)[:len(h)-1]),K)
            # The ratio uses the evaluator and the formal derivative at physical roots.
            for x,e in zip(ps,a):
                z=inv(x);d=[Q[j] if j&1 else 0 for j in range(1,len(Q))]
                assert eval_poly(Q,z)==0 and eval_poly(N,z)==mul(e,eval_poly(d,z))
                maxs+=1
    return dict(lanes=256,checked_physical_symbols=maxs)

def run(path):
    spec=v.ProblemSpecDQI.benchmark_instance()
    tab=v.FieldTables(km.GF2Field(12))
    w,n,seed=17,128,202611290418
    s,e,phi=v.sample_shots(spec,tab,np.random.default_rng(seed),n,np.eye(36)[w])
    a=v.to_bits(s,12); b=v.to_bits(e,12)
    snapshots=[]; gaps=[]
    bitw=(1<<np.arange(12))[None,:,None]
    with path.open('rb') as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mm,tempfile.TemporaryDirectory() as td:
        q,nb,named,regs,ps=header(mm)
        ss=[x-(1<<31) for i in range(70) for x in named['S'+str(i)]]
        ee=[x for i in range(4095) for x in named['E'+str(i)]]
        qr=km.array([km.q(i) for i in range(q)]); sr=km.array([km.q(i) for i in ss]); er=km.array([km.b(i) for i in ee])
        block=2_000_000
        # Densify the known final arithmetic suffix, not the appended guard.
        checkpoints=set(range(821_000_000,867_975_000,250_000))|{827_000_000,867_974_972,867_975_812}
        bounds=sorted(set(range(block,ps[1][1],block))|checkpoints|{ps[1][1]})
        sim=km.Simulator(batch_size=n,seed=seed+1,debug_print=False)
        zero=km.Simulator(batch_size=n,seed=seed+1,debug_print=False)
        zphase=[]; relphase=[]
        for j,(off,piece) in enumerate(zip(bounds,chunks(mm,q,nb,named,regs,ps,Path(td)/'piece.kmb',block=block,cuts=checkpoints),strict=True)):
            c=km.Circuit.from_file(str(piece))
            if j==0:
                sim.use_same_registers_as(c);sim.write_across_shots(sr,a);sim.write_across_shots(er,b)
                zero.use_same_registers_as(c);zero.write_across_shots(sr,a);zero.write_across_shots(er,np.zeros_like(b))
            sim.do(c);zero.do(c);del c
            snapshots.append(np.packbits(sim.read_across_shots(qr),axis=1))
            ap=sim.read_phase_flipped_across_shots()
            zp=zero.read_phase_flipped_across_shots()
            gaps.append(int(np.count_nonzero(ap^phi)))
            zphase.append(int(np.count_nonzero(zp)))
            relphase.append(int(np.count_nonzero(ap^zp^phi)))
        paired_values_equal=np.array_equal(sim.read_across_shots(qr),zero.read_across_shots(qr))
        ssout=(sim.read_across_shots(sr).reshape(70,12,n)*bitw).sum(axis=1).T
    if not all(not any(fir(H,[int(x)^int(y) for x,y in zip(S,B)])) for S,B in zip(s,ssout)):
        raise ValueError("new panel violates frozen weight-17 condition")
    pairs=[local_pair(list(map(int,S)),list(map(int,B)),w) for S,B in zip(s,ssout)]
    patterns={k:np.asarray([x[i] for x in pairs],dtype=np.int64).T for i,k in enumerate(("R","A","Q","N"))}
    def div(a,b):
        return np.where(a,tab.antilog[(tab.log[a]-tab.log[b])%4095],0)
    targets={}
    for k,expect in patterns.items():
        # Canonicalize relative to any coefficient nonzero in every lane.
        for order, p in (('forward',expect),('reversed',expect[::-1])):
            for j in np.flatnonzero((p!=0).all(axis=1)):
                p1=div(p,p[j])
                signature=(len(p),int(j), tuple(np.packbits(p1!=0,axis=1)[0]))
                targets.setdefault(signature,[]).append((k,order,int(j),p1))
    hits=[]
    for t,(off,packed) in enumerate(zip(bounds,snapshots)):
        inp=np.unpackbits(packed,axis=1)[:,:n]
        view=np.lib.stride_tricks.sliding_window_view(inp,12,axis=0)
        for wire_layout, src in (('numerical',view),('bit_reversed',view[:,:,::-1])):
            words=(src*(1<<np.arange(12))[None,None,:]).sum(axis=2)
            # A starting offset can be any qubit, not only 12-aligned words.
            for length,j,fingerprint in targets:
                positions=np.arange(q-12*length+1)
                valid=(words[positions+12*j]!=0).all(axis=1)
                m=np.packbits(words[positions]!=0,axis=1)
                pos=positions[valid & (m==fingerprint).all(axis=1)]
                if len(pos)==0: continue
                got=div(words[pos[:,None]+np.arange(length)*12],words[pos[:,None]+12*j])
                for k,orientation, jj, model in targets[length,j,fingerprint]:
                    which=np.flatnonzero((got==model).all(axis=(1,2)))
                    for p in pos[which]:
                        hits.append(dict(cut=off,first_q=int(p),kind=k,order=orientation,bit_layout=wire_layout))
    # Pair co-location requires consistent scaling, tested separately from hit discovery.
    return dict(scope="unmodified SHA-pinned #385 projective contiguous-word search; no phase attribution without seam",
        sha256=hashlib.file_digest(path.open('rb'),'sha256').hexdigest(),seed=seed,shots=n,
        cuts=len(bounds),tail_gaps=[dict(cut=x,phase_errors=gaps[bounds.index(x)],
            zero_query_phase_errors=zphase[bounds.index(x)],
            paired_relative_phase_errors=relphase[bounds.index(x)]) for x in (867_974_972,867_975_812,bounds[-1])],
        paired_masks_final_qubits_equal=bool(paired_values_equal),
        first_exact_relative_windows=[int(x) for x,y in zip(bounds,relphase) if y==0][:32],
        unique_hits=list({tuple(x.values()):x for x in hits}.values()),
        synthetic=local_selftest())
if __name__=='__main__':
    import sys
    print(json.dumps(run(Path(sys.argv[1])) if len(sys.argv)>1 else local_selftest(),indent=2))
