"""Shorten a KMB product-history code to a single two-body group on both tapes.
A logical low data bit has no effect on any AND control. Its transported
direction lets each product update this logical bit via free CNOT conjugation.
"""
from pathlib import Path
import pickle,argparse,json
import numpy as np
from verify_flexible import parse,targets,initial
from native_kmb import NativeKMB,Op

def factors(folder,k):
    words=np.load(folder/'submission.npz')['angle_words'];n=len(words)
    c=parse(folder/f'angle_k_{k}.kmb');ends=targets(words)
    a=initial(c,ends[k],n);b=initial(c,ends[k+1],n)
    state=[x|(y<<n) for x,y in zip(a,b)]
    directions=[(1<<(q-11)) if 11<=q<46 and (q-11)%7<5 else 0 for q in range(128)]
    mask=(1<<(2*n))-1
    reps=[(0,'constant',0,None)]+[(0,'address',i,None) for i in range(11)]
    table=[mask]+state[:11]
    for t,(raw,qs,_,_) in enumerate(c['ops']):
        op=raw&127
        if op==17:state[qs[0]]^=mask
        elif op==33:
            a,b=qs;state[b]^=state[a];directions[b]^=directions[a]
        elif op==34:
            a,b=qs;state[a],state[b]=state[b],state[a];directions[a],directions[b]=directions[b],directions[a]
        elif op==49:
            a,b,z=qs
            assert not (directions[a] or directions[b])
            table.append(state[a]&state[b]);state[z]^=table[-1]
            reps.append((t,'product',qs,directions.copy()))
        elif op==80:
            assert not directions[qs[0]]
            state[qs[0]]=0
    return n,reps,table

def shorten(table,n,g,rows=127):
    # Impose equality on both tapes and vanishing outside this group.
    inside=((1<<rows)-1)<<(76+rows*g);mask=(1<<n)-1
    elim={};basis={}
    for idx,val in enumerate(table):
        x=(((val>>n)^(val&mask))<<n)|(val&mask&~inside)
        cert=1<<idx
        while x:
            h=x.bit_length()-1
            if h not in elim:elim[h]=(x,cert);break
            y,c=elim[h];x^=y;cert^=c
        if x:continue
        u=0; t=cert
        while t:
            j=t&-t;t^=j;u^=table[j.bit_length()-1]&mask
        while u:
            h=u.bit_length()-1
            if h not in basis:basis[h]=(u,cert);break
            y,c=basis[h];u^=y;cert^=c
    return list(basis.values())

def supports(folder):
    rows=[];books={}
    for k in range(15):
        n,_,tab=factors(folder,k)
        groups=[]
        for g in range(9):
            base=shorten(tab,n,g)
            count=len(base)
            if count>16:
                # Search affine basis neighborhoods when the full space is large.
                candidates=base+[(a^b,c^d)for i,(a,c) in enumerate(base) for b,d in base[:i]]
            else:
                candidates=[(0,0)]
                for a,c in base:candidates+=[(x^a,y^c)for x,y in candidates]
            distinct={s:t for s,t in candidates if s and s.bit_count()<=30}
            groups.append((count,len(distinct),min((m.bit_count() for m in distinct),default=None)))
            for m,t in distinct.items():books[(k,g,m)]=t
        rows.append(groups);print(k,groups,flush=True)
    return books,rows

def emit(folder,new,choice):
    z=dict(np.load(folder/'submission.npz'));words=z['angle_words'].copy()
    books,_=supports(folder);new.mkdir(exist_ok=True)
    for k in range(15):
        c=NativeKMB.read(folder/f'angle_k_{k}.kmb');n,reps,_=factors(folder,k)
        gates={};prefix=[]
        for g,m,bit in choice.get(k,[]):
            cert=books[(k,g,m)];affected=[i for i in range(n)if m>>i&1]
            lane,p=divmod(bit,7); assert p<5
            cols=np.arange(k*5+lane,75,5)
            words[np.ix_(affected,cols)]^=1<<p
            for i in range(len(reps)):
                if not(cert>>i&1):continue
                t,typ,q,ds=reps[i]
                if typ=='constant':prefix.append(Op(17,(11+bit,)))
                elif typ=='address':prefix.append(Op(33,(q,11+bit)))
                else:
                    v=sum(1<<j for j,a in enumerate(ds) if a>>bit&1)
                    gates[t]=gates.get(t,0)^v
        ops=prefix[:]
        for i,o in enumerate(c.ops):
            if i not in gates:ops.append(o);continue
            a,b,old=o.wires;mask=(1<<old)^gates[i]
            if not mask:continue
            dest=old if mask>>old&1 else (mask&-mask).bit_length()-1
            assert not(mask&(1<<a|1<<b))
            copies=[Op(33,(dest,j))for j in range(128)if j!=dest and mask>>j&1]
            ops.extend(copies);ops.append(Op(49,(a,b,dest)));ops.extend(reversed(copies))
        c.ops=ops;(new/f'angle_k_{k}.kmb').write_bytes(c.to_bytes())
    z['angle_words']=words
    from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
    z['U']=reconstruct_u_vectors(words[76:]/64,z['tree_edges']).reshape(9,127,76)
    np.savez_compressed(new/'submission.npz',**z)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('folder',type=Path);ap.add_argument('output',type=Path);aa=ap.parse_args()
    d,c=supports(aa.folder);pickle.dump(d,open(aa.output,'wb'));aa.output.with_suffix('.json').write_text(json.dumps(c))
