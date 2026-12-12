"""Intersect three local shear spaces on the complement of a group.
Separate affine shifts are allowed at each site. A target correction can be
added independently at every site. Coordinates are both reachable endpoints.
"""
import argparse,itertools,json,sys,time
from pathlib import Path
import numpy as np
from triple import sites_for,decode,canon

BITS=129
STRIDE=2*BITS
TM=(1<<BITS)-1


def dims(rows):
    piv={}
    for a,z in rows:
        while a:
            h=a.bit_length()-1
            if h not in piv:piv[h]=a,z;break
            b,y=piv[h];a^=b;z^=y
    return piv


def site_space(st,tpe,n,mask,aff):
    f,r=st[4][tpe],st[5][tpe];rows=[]
    for val,tag in st[3]:
        fwd=f&val;rev=r&val
        if fwd or rev:rows.append((fwd|((fwd^rev)<<n),tag))
        if aff:rows.append((val,tag<<BITS))
    return list(dims(rows).values())


def solve(sites, outside,n,special=2):
    # Each local generator maps to its two off-group/equality constraints
    # under the direction relation W=U XOR V. Keep certificates in the kernel.
    piv={};ker=[];lift=2*n
    for i,space in enumerate(sites):
        for col,tag in space:
            g=col&outside; t=tag<<(i*STRIDE)
            v=g if i==0 else g<<lift if i==1 else g|(g<<lift)
            while v:
                h=v.bit_length()-1
                if h not in piv:
                    piv[h]=v,t;break
                b,s=piv[h];v^=b;t^=s
            else: ker.append(t)
    return ker


def main(a):
    sys.path[:0]=[str(a.verifier),str(a.directions)]
    from verify_native_extended import parse,targets,initial
    from directions import products
    w=np.load(a.family/'submission.npz')['angle_words'];N=len(w);M=(1<<N)-1;T=targets(w)
    gs=[((1<<76)-1)]+[((1<<127)-1)<<(76+j*127) for j in range(9)]
    allrecs=[];stats=[];start=time.time()
    variants=list(itertools.product(range(3),repeat=3)) if a.exhaustive else [(0,0,0),(1,1,1),(2,2,2),(0,1,2)]
    for k in a.banks:
        info=sites_for(parse(a.family/f'angle_k_{k}.kmb'),T[k],T[k+1],N,initial,products)
        triples=[(u,v,u^v)for u,v in itertools.combinations(sorted(info),2)if u^v>v and u^v in info]
        spaces={(d,t):site_space(rec,t,N,M,a.affine)for d,rec in info.items() for t in range(3)}
        allseen=set();rs=[];ns=ns2=0
        for ti,abc in enumerate(triples[:a.limit]):
            for typ in variants:
                ss=[spaces[d,t] for d,t in zip(abc,typ)]
                for group,inside in enumerate(gs,-1):
                    ker=solve(ss,(M^inside)|(M<<N),N);recs=[];ns+=1;codes=set()
                    for tag in ker:
                        vals=[]; changes=[]
                        for j,(d,t) in enumerate(zip(abc,typ)):
                            s=info[d];piece=tag>>(j*STRIDE);shift=piece&TM;aff=(piece>>BITS)&TM
                            fs=decode(shift,s[2]);fa=decode(aff,s[2]);vals.append((fs&s[4][t])^fa)
                            changes.append(dict(bank=k,index=s[0],wires=list(s[1]),da=shift if t!=0 else 0,db=shift if t!=1 else 0,aff=aff))
                        a1,a2=vals[0]^vals[2],vals[1]^vals[2]
                        if not (a1|a2):continue
                        assert not ((a1|a2)&~inside)
                        key=(a1,a2)
                        if key in codes:continue
                        codes.add(key)
                        if not (vals[0]&(~inside&M)):continue
                        ns2+=1
                        recs.append((a1,a2,tag,vals[0]&(~inside&M),changes))
                    # Also seek short traces obtained by two/three independent collision generators.
                    combs=[(j,)for j in range(len(recs))]
                    if len(recs)<=15:combs+=list(itertools.combinations(range(len(recs)),2))
                    if len(recs)<=10:combs+=list(itertools.combinations(range(len(recs)),3))
                    for inds in combs:
                        a1=a2=tag=nonlocalpart=0
                        for j in inds:
                            x,y,t,out,_=recs[j];a1^=x;a2^=y;tag^=t;nonlocalpart^=out
                        active=a1|a2
                        if not active or not nonlocalpart or active.bit_count()>a.weight:continue
                        key=(k,abc,a1,a2)
                        if key in allseen:continue
                        allseen.add(key);ee=[]
                        for j,(d,t) in enumerate(zip(abc,typ)):
                            site=info[d];piece=tag>>(j*STRIDE);sv=piece&TM;av=(piece>>BITS)&TM
                            ee.append(dict(bank=k,index=site[0],wires=list(site[1]),da=sv if t!=0 else 0,db=sv if t!=1 else 0,aff=av))
                        rows=[j for j in range(N) if active>>j&1]
                        rs.append(dict(bank=k,group=group,sites=ee,directions=abc,rows=rows,
                                       deltas=[(abc[0] if a1>>j&1 else 0)^(abc[1] if a2>>j&1 else 0) for j in rows],canceled_outside=nonlocalpart.bit_count()))
            if ti%4==0:
                print(k,ti+1,'of',len(triples),'systems',ns,'nonlocal',ns2,'short',len(rs),'sec',round(time.time()-start,1),flush=True)
                a.output.write_text(json.dumps(dict(stats=stats,records=allrecs+rs),separators=(',',':')))
        stats.append(dict(bank=k,triples=len(triples[:a.limit]),systems=ns,nonlocal_rows=ns2,short=len(rs)))
        allrecs.extend(rs);a.output.write_text(json.dumps(dict(stats=stats,records=allrecs),separators=(',',':')))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for arg in ('family','verifier','directions','output'):p.add_argument('--'+arg,type=Path,required=True)
    p.add_argument('--weight',type=int,default=8);p.add_argument('--banks',nargs='+',type=int,default=[14]);p.add_argument('--exhaustive',action='store_true');p.add_argument('--affine',action='store_true');p.add_argument('--limit',type=int,default=1000);main(p.parse_args())
