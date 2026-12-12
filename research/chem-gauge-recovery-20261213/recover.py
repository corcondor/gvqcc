"""Exact Givens-ray / physical fanout solver on the verified 3185 family.
Independent replacement for truncated Dec 13 scripts, not recovered bytes.
Original KMB attribution: Syed Asad Ali and contributors; retain notices.
No adoption or submission. A candidate must be a real complete circuit.
"""
from __future__ import annotations
import argparse, hashlib, json, random
from pathlib import Path
import numpy as np
import kickmix as km
from native_kmb import NativeKMB, Op
from dfthcsos.scoreinfra.circuits import register_layout, recover_words_from_circuits

BASE_SHA="b11431443065a3a608113e94442a731925f050961093f4385183a678243c97b0"
N=1219
MASK=(1<<N)-1
ADDRESSES=np.arange(N,dtype=np.uint32)
ADDR=[int.from_bytes(np.packbits((ADDRESSES>>i)&1,bitorder="little"),"little") for i in range(11)]
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def bits(v):
    while v:
        b=v&-v
        yield b.bit_length()-1
        v^=b
def xor(vs):
    v=0
    for w in vs: v^=w
    return v
def mv(rows,v): return sum(((r&v).bit_count()&1)<<i for i,r in enumerate(rows))
def mask(a): return int.from_bytes(np.packbits(np.asarray(a,dtype=np.uint8),bitorder="little"),"little")
def reduce(B,v,m=0):
    while v:
        k=v.bit_length()-1
        if k not in B: break
        w,t=B[k];v^=w;m^=t
    return v,m
def add(B,v,m=0):
    v,m=reduce(B,v,m)
    if v: B[v.bit_length()-1]=(v,m)
    return v,m
def span(vs):
    B={}
    for v in vs: add(B,v)
    return [v for v,m in B.values()]

def ray_constraints(words,edges):
    """Exact integer sign/magnitude constraints on word XOR deviations.
    On each nonzero tree branch v' = +/-v (mod 64) preserves magnitudes.
    A zero parent makes its angles irrelevant. At 0/pi/2 only the
    surviving branch sign matters. Track all final nonzero signs relatively.
    """
    allrows=[]
    for a in range(len(words)):
        signs=[None]*76;signs[0]=0;visited={0};rows=[]
        for i,(p,c) in enumerate(edges):
            p,c=int(p),int(c)
            assert p in visited and c not in visited
            visited.add(c)
            v=int(words[a,i]);shift=7*i;high=1<<(shift+6)
            if signs[p] is None: continue
            g=v^((-v)%128);gl=g&63;old=signs[p]
            if gl:
                j=(gl&-gl).bit_length()-1;sgn=1<<(shift+j)
                for b in range(6):
                    z=(1<<(shift+b))^(sgn if (gl>>b)&1 else 0)
                    if z: rows.append(z)
                k=high^(sgn if g>>6 else 0)
                signs[p]=old^k;signs[c]=old^k^sgn
                assert v%64 not in (0,32)
            else:
                rows.extend(1<<(shift+j) for j in range(6))
                if v%64==0: signs[p]=old^high
                elif v%64==32: signs[p]=None;signs[c]=old^high
                else: raise AssertionError((i,v,g))
        active=[s for s in signs if s is not None]
        rows.extend(s^active[0] for s in active[1:] if s!=active[0])
        allrows.append(span(rows))
    return allrows
def ray_vectors(w,edges):
    u=np.zeros((len(w),76));u[:,0]=1
    for j,(p,c) in enumerate(edges):
        x=u[:,p].copy();y=u[:,c].copy();t=w[:,j]*np.pi/64
        u[:,p]=np.cos(t)*x-np.sin(t)*y
        u[:,c]=np.sin(t)*x+np.cos(t)*y
    return u
def gauge_check(words,edges,rows):
    rng=random.Random(1213);chosen=list(range(0,len(words),7));ws=[]
    for a in chosen:
        B={}
        for r in rows[a]:add(B,r)
        v=rng.getrandbits(525)
        for j,(r,_) in sorted(B.items()):
            if (r&v).bit_count()&1:v^=1<<j
        assert all(not ((r&v).bit_count()&1) for r in rows[a])
        ws.append([int(words[a,i])^((v>>(7*i))&127) for i in range(75)])
    x=ray_vectors(words[chosen],edges);y=ray_vectors(np.array(ws),edges)
    err=float(np.max(np.minimum(np.max(abs(x-y),axis=1),np.max(abs(x+y),axis=1))))
    assert err<1e-12,err
    return {"random_exact_kernel_checks":len(chosen),"max_numeric_ray_error":err}

def run_bits(k,wordids,sel,init):
    q=[0]*k.header[1]
    for j,t in enumerate(sel):q[t]=ADDR[j]
    for j,t in enumerate(wordids):q[t]=mask((init[:,j//7]>>(j%7))&1)
    product={};depth=0
    for i,o in enumerate(k.ops):
        c=o.raw&127;w=o.wires
        if c==1:
            depth+=1 if o.condition is not None else -1
            assert depth>=0
            continue
        if c in (0,16,32,48,64,65,66):continue
        assert depth==0 and o.condition is None,("conditional data operation",i,c)
        if c==80:q[w[0]]=0
        elif c==17:q[w[0]]^=MASK
        elif c==33:q[w[1]]^=q[w[0]]
        elif c==49:
            z=q[w[0]]&q[w[1]];product[i]=z;q[w[2]]^=z
        elif c==34:q[w[0]],q[w[1]]=q[w[1]],q[w[0]]
        else:raise ValueError(("unsupported opcode",i,c))
    assert depth==0
    for j,t in enumerate(sel):assert q[t]==ADDR[j]
    assert not any(v for j,v in enumerate(q) if j not in set(sel+wordids))
    return [q[t] for t in wordids],product
def table(cols):
    out=np.zeros((N,5),dtype=np.int64)
    for j,v in enumerate(cols):
        out[:,j//7]|=np.unpackbits(np.frombuffer(v.to_bytes((N+7)//8,"little"),dtype=np.uint8),bitorder="little")[:N].astype(np.int64)<<(j%7)
    return out
def input_map(k,wordids):
    q=[0]*k.header[1];B=[]
    for j,t in enumerate(wordids):q[t]=1<<j
    for o in k.ops:
        c=o.raw&127;w=o.wires
        if c==33:q[w[1]]^=q[w[0]]
        elif c==34:q[w[0]],q[w[1]]=q[w[1]],q[w[0]]
        elif c==49:B.extend(q[t] for t in w[:2])
        elif c in (16,32,48):B.extend(q[t] for t in w)
        elif c==80:B.append(q[w[0]]);q[w[0]]=0
        elif c not in (0,1,17,64,65,66):raise ValueError(c)
    B.extend(v for j,v in enumerate(q) if j not in wordids)
    return [q[t] for t in wordids],span(B)
def terminal(k,wordids):
    """Physical target fanout directions whose suffix observes no controls,
    measurement arguments, phase arguments or nonword outputs.
    """
    v=[None]*k.header[1];out={}
    for j,t in enumerate(wordids):v[t]=1<<j
    for i in reversed(range(len(k.ops))):
        o=k.ops[i];c=o.raw&127;w=o.wires
        if c==49:
            a,b,t=w
            if v[t]:
                D={};add(D,v[t],1<<t);basis=[(v[t],1<<t)]
                for r,d in enumerate(v):
                    if r in (a,b,t) or not d:continue
                    z,_=add(D,d,1<<r)
                    if z:basis.append((d,1<<r))
                out[i]=(v[t],basis)
            v[a]=v[b]=None
        elif c==33:
            a,b=w;v[a]=None if v[a] is None or v[b] is None else v[a]^v[b]
        elif c==34:a,b=w;v[a],v[b]=v[b],v[a]
        elif c in (16,32,48,80):
            for t in w:v[t]=None
        elif c not in (0,1,17,64,65,66):raise ValueError(c)
    return out
def lin_col(rows,cols): return [xor(cols[j] for j in bits(r)) for r in rows]
def ray_bad(delta,rows):
    out=[]
    for a in range(N):
        d=sum(int(delta[a,i])<<(7*i) for i in range(75))
        if any((r&d).bit_count()&1 for r in rows[a]):out.append(a)
    return out
def signature_data(maps,rows,panel):
    offsets=[];nlin=0
    for A,B in maps:
        offsets.append((nlin,len(B)));nlin+=2*len(B)+35
    nphys=max(len(rows[a]) for a in panel);L=(nlin+nphys+7)//8
    phys=[]
    for a in panel:
        c=[0]*525
        for i,r in enumerate(rows[a]):
            for j in bits(r):c[j]|=1<<i
        phys.append(c)
    def sig(k,u):
        prev=0;lin=0;globald=0
        for j,(A,B) in enumerate(maps):
            d=mv(A,prev)^(u if j==k else 0)
            off,nb=offsets[j]
            lin|=(mv(B,prev)|(mv(B,d)<<nb)|((mv(A,d)^prev)<<(2*nb)))<<off
            globald|=d<<(35*j);prev=d
        rr=(u<<(offsets[k][0]+2*offsets[k][1])).to_bytes(L,"little")
        ii=list(bits(globald))
        f=int.from_bytes(b"".join((lin|(xor(c[j] for j in ii)<<nlin)).to_bytes(L,"little") for c in phys),"little")
        return f,int.from_bytes(rr*len(panel),"little")
    masks={};cache={}
    one=b"\xff"*L;zero=b"\0"*L
    def pm(p):
        if p not in masks:masks[p]=int.from_bytes(b"".join(one if (p>>a)&1 else zero for a in panel),"little")
        return masks[p]
    def col(k,u,pf,pr):
        key=k,u
        if key not in cache:cache[key]=sig(k,u)
        f,r=cache[key]
        return (f&pm(pf))^(r&pm(pr))
    return col
def changes(solution,variables):
    z={}
    for j in bits(solution):
        k,i,u,pf,pr,phys=variables[j];key=k,i
        z[key]=z.get(key,0)^u
    return z
def full_check(solution,variables,maps,rows):
    perturb=[[0]*35 for _ in maps];rev=[[0]*35 for _ in maps]
    for j in bits(solution):
        k,i,u,pf,pr,_=variables[j]
        for b in bits(u):perturb[k][b]^=pf;rev[k][b]^=pr
    prev=[0]*35;outs=[];bad=0
    for k,(A,B) in enumerate(maps):
        d=[u^v for u,v in zip(lin_col(A,prev),perturb[k])]
        for v in lin_col(B,prev)+lin_col(B,d):bad|=v
        for u,v,w in zip(lin_col(A,d),prev,rev[k]):bad|=u^v^w
        outs.append(table(d));prev=d
    delta=np.concatenate(outs,axis=1)
    return sorted(set(bits(bad))|set(ray_bad(delta,rows))),delta
def solve(variables,gates,maps,rows,panel,limit=24):
    """Full 15-bank linear elimination. Project kernel generators onto every
    affected gate, and combine them to make a whole paid gate vanish.
    """
    col=signature_data(maps,rows,panel);B={};projections={};found={};deps=0
    for j,(k,i,u,pf,pr,ph) in enumerate(variables):
        if j%1000==0: print("elimination",j,len(B),deps,len(found),flush=True)
        v,m=add(B,col(k,u,pf,pr),1<<j)
        if v:continue
        deps+=1;effect=changes(m,variables)
        for key,d in effect.items():
            if key not in gates or not d or key in found:continue
            P=gates[key][0];G=projections.setdefault(key,{})
            add(G,d,m);rem,sol=reduce(G,P)
            if rem==0 and sol:
                ch=changes(sol,variables)
                deleted=[t for t,d0 in ch.items() if t in gates and d0==gates[t][0]]
                if deleted:found[key]=(sol,len(deleted),len(ch))
        if len(found)>=limit:break
    uniq={v[0]:v for v in found.values()}
    return sorted(uniq.values(),key=lambda x:(-x[1],x[2])),{"variables_processed":j+1,"rank":len(B),"kernel_generators":deps,"projected_deletion_witnesses":len(found),"sample_addresses":len(panel)}
def emit_family(parent,out,tapes,wordids,sel,gates,variables,solution,delta,params):
    out.mkdir(parents=True,exist_ok=True);mod=changes(solution,variables);parts=[]
    for k,t in enumerate(tapes):
        ops=[]
        for i,o in enumerate(t.ops):
            d=mod.get((k,i),0)
            if not d:ops.append(o);continue
            P,basis=gates[k,i];u=P^d
            if not u:continue
            D={}
            for x,phys in basis:add(D,x,phys)
            r,pm=reduce(D,u);assert r==0
            target=list(bits(pm));assert target
            aa,bb=o.wires[:2];assert aa not in target and bb not in target
            t0=target[0];ops.extend(Op(33,(t0,z)) for z in target[1:])
            ops.append(Op(49,(aa,bb,t0)))
            ops.extend(Op(33,(t0,z)) for z in reversed(target[1:]))
        for j in bits(solution):
            bk,i,u,pf,pr,ph=variables[j]
            if bk!=k or i>=0:continue
            idx=-i-1;target=wordids[u.bit_length()-1]
            ops.append(Op(17,(target,)) if idx==0 else Op(33,(sel[idx-1],target)))
        p=out/f"angle_k_{k}.kmb";t.ops=ops;p.write_bytes(t.to_bytes())
        tapes[k]=NativeKMB.read(parent/f"angle_k_{k}.kmb")
        parts.append({"bank":k,"sha256":sha(p),"paid":int(km.Circuit.from_file(str(p),format="kmb").operation_statistics().num_toffoli_like)})
    z=dict(params);z["angle_words"]=z["angle_words"]^delta
    np.savez(out/"submission.npz",**z)
    return parts,z["angle_words"]
def main():
    ap=argparse.ArgumentParser();ap.add_argument("--parent",type=Path,required=True);ap.add_argument("--out",type=Path,required=True);ap.add_argument("--rounds",type=int,default=16);ap.add_argument("--mode",choices=["delete","fanout"],default="fanout");a=ap.parse_args()
    a.out.mkdir(parents=True,exist_ok=True);receipt=a.out/"receipt.json"
    rec={"scope":"accepted 3185 parent; exact ray and physical forward/reverse safe fanout","status":"STARTED","mode":a.mode,"rounds":[]}
    def save():receipt.write_text(json.dumps(rec,indent=2)+"\n")
    save();assert sha(a.parent/"submission.npz")==BASE_SHA
    params=dict(np.load(a.parent/"submission.npz",allow_pickle=False));words=params["angle_words"];edges=params["tree_edges"]
    assert words.shape==(N,75)
    rows=ray_constraints(words,edges);rec["gauge_check"]=gauge_check(words,edges,rows)
    native=[km.Circuit.from_file(str(a.parent/f"angle_k_{k}.kmb"),format="kmb") for k in range(15)]
    layout=register_layout(native);sel=[q.id for q in layout.selection];wordids=[q.id for w in layout.words for q in w]
    assert len(sel)==11 and len(wordids)==35
    tapes=[];maps=[];gates={};aff=[];extra=[];deletions=[];parent_paid=0
    for k in range(15):
        p=a.parent/f"angle_k_{k}.kmb";t=NativeKMB.read(p);assert t.to_bytes()==p.read_bytes()
        tapes.append(t);A,B=input_map(t,wordids);maps.append((A,B))
        prev=np.zeros((N,5),dtype=np.int64) if k==0 else words[:,5*k-5:5*k]
        curr=words[:,5*k:5*k+5]
        out,pf=run_bits(t,wordids,sel,prev);assert np.array_equal(table(out),curr),k
        out,pr=run_bits(t,wordids,sel,curr);assert np.array_equal(table(out),prev),k
        old=terminal(t,wordids)
        for i,(P,basis) in old.items():
            gates[k,i]=(P,basis)
            for j,(u,ph) in enumerate(basis):
                v=(k,i,u,pf[i],pr[i],ph)
                if j==0:deletions.append(v)
                elif a.mode=="fanout":extra.append(v)
        for j in range(35):
            for l,p0 in enumerate([MASK]+ADDR):aff.append((k,-1-l,1<<j,p0,p0,0))
        paid=int(native[k].operation_statistics().num_toffoli_like);parent_paid+=paid
        print("BANK",k,"paid",paid,"terminal",len(old),"input constraints",len(B),flush=True)
    assert parent_paid==3185,parent_paid
    variables=aff+extra+deletions
    rec.update(parent_paid=parent_paid,terminal_gates=len(gates),variable_counts=[len(aff),len(extra),len(deletions)],input_constraint_ranks=[len(b) for _,b in maps]);save()
    rng=random.Random(1213);panel=sorted(set(range(0,N,31))|set(rng.sample(range(N),24)))
    for round_no in range(a.rounds):
        print("ROUND",round_no,"panel",len(panel),"variables",len(variables),flush=True)
        candidates,rr=solve(variables,gates,maps,rows,panel)
        rr.update(round=round_no,full_checks=[]);rec["rounds"].append(rr);save()
        if not candidates:
            rec["status"]="NO_DELETION_IN_TESTED_LINEAR_MODEL";save();return
        badset=set()
        for sol,ng,nc in candidates:
            bad,delta=full_check(sol,variables,maps,rows)
            rr["full_checks"].append({"deleted":ng,"changes":nc,"bad_count":len(bad),"first_bad":bad[:16]});save()
            if bad:badset.update(bad);continue
            target=a.out/"candidate";parts,newwords=emit_family(a.parent,target,tapes,wordids,sel,gates,variables,sol,delta,params)
            actual=sum(x["paid"] for x in parts);rec["candidate_banks"]=parts;rec["candidate_paid"]=actual;save()
            assert actual<parent_paid,(actual,parent_paid)
            new=[km.Circuit.from_file(str(target/f"angle_k_{k}.kmb"),format="kmb") for k in range(15)]
            assert all(c.num_qubits<=128 for c in new)
            for seed in (1213,1214):
                w,lay,paid=recover_words_from_circuits(new,num_vectors=N,num_angles=75,shots_per_address=64,seed=seed)
                assert np.array_equal(w,newwords),(seed,"wrong words")
                rec.setdefault("native",[]).append({"seed":seed,"shots":N*64,"forward_reverse_paid":float(paid),"word_mismatches":0});save()
            rec["status"]="NATIVE_BOTH_PANELS_PASS_PHYSICS_RAY_EXACT";save();return
        additions=sorted(badset-set(panel))
        if not additions:rec["status"]="NO_NEW_COUNTEREXAMPLE";save();return
        rng.shuffle(additions);panel=sorted(set(panel)|set(additions[:max(64,len(panel)//2)]))
    rec["status"]="ROUND_BUDGET_EXHAUSTED";save()
if __name__=="__main__":main()
