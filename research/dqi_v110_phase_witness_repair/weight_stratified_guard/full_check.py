"""Scope-preserving streaming replay using the official DQI sampler and cost law."""
import argparse, hashlib, json, mmap, struct, tempfile
from importlib.metadata import version
from pathlib import Path
import numpy as np
import kickmix as km
import verify_submission_dqi as v

def header(mm):
    q,b,nreg=struct.unpack_from('<III',mm,20)
    off=104; packets={}; regs=bytearray(); named={}
    while off<len(mm):
        kind,n=struct.unpack_from('<QQ',mm,off)
        loc=off+16
        if kind==0:
            l,c=struct.unpack_from('<II',mm,loc)
            name=mm[loc+8:loc+8+l].decode()
            named[name]=struct.unpack_from('<'+'I'*c,mm,loc+8+l)
            regs.extend(mm[off:loc+n])
        else:
            assert kind not in packets
            packets[kind]=(loc,n)
        off=loc+n
    assert len(named)==nreg and off==len(mm) and set(packets)==set(range(1,12))
    return q,b,named,regs,packets

def chunks(mm,q,b,named,regs,ps,path,block=8_000_000,cuts=()):
    n=ps[1][1]; ops=np.frombuffer(mm,np.uint8,n,ps[1][0])
    assert ps[10][1]==0 and mm[ps[11][0]:sum(ps[11])]==bytes(8)
    buf=b'__extent_900q_streaming__'
    assert buf.decode() not in named
    ext=struct.pack('<II',len(buf),2)+buf+struct.pack('<II',q-1+(1<<31),b-1)
    regs=bytes(regs)+struct.pack('<QQ',0,len(ext))+ext
    curs=[0]*12; depth=0
    bounds=sorted(set(range(0,n,block))|{n}|set(cuts))
    for start,end in zip(bounds,bounds[1:]):
        a=ops[start:end]
        stack=(a==129).astype(np.int32)
        stack[a==1]=-1
        np.cumsum(stack,out=stack)
        stack+=depth
        assert stack.min()>=0
        depth=int(stack[-1])
        part=ops[start:end]
        arity=np.bincount((part>>4)&3,minlength=4)
        a3,a2,a1=map(int,(arity[3],arity[2],arity[1]))
        bt=int(np.count_nonzero(part&64))
        bc=int(np.count_nonzero(part&128))
        counts=[0,end-start,a3,a3,a3,a2,a2,a1,bt,bc,0,0]
        with path.open('wb') as f:
            f.write(mm[:16]+struct.pack('<4I9Q',2,q,b,len(named)+1,end-start,a3,a2,a1,bt,bc,0,0,0))
            f.write(regs)
            for i in range(1,12):
                k=1 if i==1 else 4
                take=counts[i]*k
                if i==11:
                    f.write(struct.pack("<QQQ",11,8,0));continue
                f.write(struct.pack('<QQ',i,take))
                pos=ps[i][0]+curs[i]
                if take:
                    with memoryview(mm)[pos:pos+take] as data:f.write(data)
                curs[i]+=take
        yield path
    assert depth==0
    assert all(curs[i]==ps[i][1] for i in range(1,11)),(curs,ps)
    del ops

def archived_cases(folder):
    for name in ("panel0", "panel4", "zero_panel", "batch165_panel"):
        file=folder/(name+".bin")
        bb=file.read_bytes()
        nb,kind,nshot,seed=struct.unpack_from("<IIIQ",bb)
        assert nb==1 and 0<nshot<=512 and len(bb)==20+64*(840+49140+1)
        flags=np.unpackbits(np.frombuffer(bb,np.uint8,offset=20).reshape(-1,64),axis=1,bitorder="little")[:,:nshot].astype(bool)
        yield name,seed,flags[:840],flags[840:840+49140],flags[-1]

def replay(p,nshot,batch,seed,archive=None):
    assert version('kickmix')=='1.0.0' and nshot%batch==0
    spec=v.ProblemSpecDQI.benchmark_instance(num_shots=nshot)
    tables=v.FieldTables(km.GF2Field(spec.degree))
    weights=v.optimal_dqi_weights(spec.m,spec.max_errors,spec.degree,spec.r)**2
    seeds=np.random.SeedSequence(seed,pool_size=8).generate_state(8*(nshot//batch),dtype=np.uint64).reshape(-1,2,4)
    def batch_inputs():
        if archive is not None:
            yield from archived_cases(archive);return
        for i,(rs,ss) in enumerate(seeds):
            sv,ev,pv=v.sample_shots(spec,tables,np.random.default_rng(int.from_bytes(rs,'little')),batch,weights)
            yield str(i),int.from_bytes(ss,'little'),v.to_bits(sv,spec.degree),v.to_bits(ev,spec.degree),pv
    with p.open('rb') as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as mm,tempfile.TemporaryDirectory() as td:
        q,b,named,regs,ps=header(mm)
        s=[x-(1<<31) for i in range(spec.n) for x in named['S'+str(i)]]
        e=[x for i in range(spec.m) for x in named['E'+str(i)]]
        assert len(s)==len(set(s))==spec.n*spec.degree
        assert len(e)==len(set(e))==spec.m*spec.degree
        sr=km.array([km.q(i) for i in s]);er=km.array([km.b(i) for i in e])
        ar=km.array([km.q(i) for i in sorted(set(range(q))-set(s))])
        sims=[]; count=0
        for path in chunks(mm,q,b,named,regs,ps,Path(td)/'stream.kmb'):
            c=km.Circuit.from_file(str(path))
            if not count:
                for name,coin_seed,sb,eb,pv in batch_inputs():
                    sim=km.Simulator(batch_size=len(pv),seed=coin_seed,debug_print=False,counting_operations=True)
                    sim.use_same_registers_as(c)
                    sim.write_across_shots(sr,sb);sim.write_across_shots(er,eb)
                    sims.append((sim,name,sb,eb,pv))
            for sim,*_ in sims:sim.do(c)
            count+=1
            del c
        val=phase=mask=paid=0; stats={}; out=hashlib.sha256()
        panels=[]
        for sim,name,sb,eb,pv in sims:
            sr_out=sim.read_across_shots(sr);ar_out=sim.read_across_shots(ar);er_out=sim.read_across_shots(er);phi=sim.read_phase_flipped_across_shots()
            ev=(sr_out!=sb).any(axis=0)|ar_out.any(axis=0)
            val+=int(ev.sum());phase+=int(((phi!=pv)&~ev).sum());mask+=int((er_out!=eb).any(axis=0).sum())
            d=sim.operation_statistics();paid+=d.num_toffoli_like
            for k,x in d.items():stats[k]=stats.get(k,0)+int(x)
            if archive is not None:panels.append(dict(name=name,shots=len(pv),value=int(ev.sum()),raw_phase=int((phi!=pv).sum()),phase=int(((phi!=pv)&~ev).sum()),mask=int((er_out!=eb).any(axis=0).sum()),paid=int(d.num_toffoli_like)))
            for y in (sr_out,ar_out,er_out,phi):out.update(np.packbits(y).tobytes())
        if archive is not None:return dict(q=q,chunks=count,out_hash=out.hexdigest(),panels=panels)
        eps=v.clopper_pearson_upper_bound(val+phase,nshot,log2_delta=v.DEFAULT_LOG2_DELTA)
        return dict(q=q,shots=nshot,seed=seed,batch=batch,chunks=count,paid=int(paid),mean_paid=paid/nshot,
                    value_errors=val,phase_errors=phase,mask_errors=mask,out_hash=out.hexdigest(),
                    dqi_cost=v.repetition_overhead(eps)*q*q*paid/nshot,paid_by_op={k:x for k,x in stats.items() if k.startswith(('CCX','CCZ','CSWAP'))})
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('kmb',type=Path)
    parser.add_argument('--shots',type=int,default=2048)
    parser.add_argument('--batch',type=int,default=256)
    parser.add_argument('--seed',type=int,default=20261129)
    parser.add_argument("--panels",type=Path)
    args=parser.parse_args()
    print(json.dumps(replay(args.kmb,args.shots,args.batch,args.seed,args.panels),indent=2))

