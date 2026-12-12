"""Screen causal CCZ fusion and existing CZ witnesses. Screening is not a proof."""
from collections import defaultdict
from itertools import combinations_with_replacement
from pathlib import Path
import json,random,re,sys
N=3133452
def parsed(path):
    out=[]
    for line in Path(path).read_text().splitlines():
        a=line.split()
        op=a[0]
        if op in ('REGISTER','APPEND_TO_REGISTER'):
            out.append((op,(),None,None));continue
        gus=None
        if 'if' in a:
            t=a.index('if')
            assert len(a)==t+2
            gus=int(a[t+1][1:]); a=a[:t]
        q=tuple(int(t[1:]) for t in a[1:] if re.fullmatch(r'q\d+',t))
        bs=[int(t[1:]) for t in a[1:] if re.fullmatch(r'b\d+',t)]
        out.append((op,q,bs[0] if bs else None,gus))
    return out
def replay(ops, xs, seed, keep=None):
    n=len(xs); full=(1<<n)-1; rng=random.Random(seed)
    h=[bytearray((n+7)//8) for _ in range(22)]
    for i,x in enumerate(xs):
        while x:
            j=(x&-x).bit_length()-1
            h[j][i>>3]|=1<<(i&7); x&=x-1
    w=[int.from_bytes(b,'little') for b in h]+[0]*14
    b=[0]*3000; stack=[full]; hist={}
    for i,(op,qs,bit,gid) in enumerate(ops):
        guard=stack[-1] & (full if gid is None else b[gid])
        if keep is None or i in keep: hist[i]=(tuple(w),guard,b[gid] if gid is not None else full,stack[-1])
        if op=='X': w[qs[0]]^=guard
        elif op=='CX': c,t=qs;w[t]^=w[c]&guard
        elif op=='CCX': c1,c2,t=qs;w[t]^=w[c1]&w[c2]&guard
        elif op in ('SWAP','CSWAP'):
            a,z=qs[-2:]; h=(w[a]^w[z])&guard
            if op=='CSWAP':h&=w[qs[0]]
            w[a]^=h;w[z]^=h
        elif op=='HMR':
            u=rng.getrandbits(n) if seed>=0 else 0
            b[bit]=(b[bit]&~guard)|(u&guard);w[qs[0]]&=~guard
        elif op=='BIT_INVERT': b[bit]^=guard
        elif op=='PUSH_CONDITION': stack.append(guard)
        elif op=='POP_CONDITION':stack.pop()
        elif op not in ('REGISTER','APPEND_TO_REGISTER','Z','CZ','CCZ','NEG','Z_POW'):raise ValueError(op)
    return hist
def prod(w, qs):
    v=w[qs[0]]
    for i in qs[1:]:v&=w[i]
    return v
if __name__=='__main__':
    ops=parsed('small.ops')
    cc=[i for i,(op,*_) in enumerate(ops) if op=='CCZ']
    rng=random.Random(196)
    xs=list(range(1,1025))+[rng.randint(1,N) for _ in range(3072)]
    keep=set().union(*(set(range(max(23,i-90),min(len(ops),i+171))) for i in cc))
    hist=replay(ops,xs,392,keep)
    # Try replacement on the original branch at its original position using
    # no extra paid gate. Also screen pair sharing on unmasked predicates.
    direct=[];pairs=[]
    for i in cc:
        _,qs,_,gid=ops[i]; w,g,b,s=hist[i]; v=prod(w,qs)
        hits=[p for p in combinations_with_replacement(range(36),2) if ((prod(w,p)^v)&g)==0]
        direct.append([i,g.bit_count(),(v&g).bit_count(),hits])
        for j in cc:
            if j<=i:continue
            wj,gj,bj,sj=hist[j];vj=prod(wj,ops[j][1])
            if not ((v^vj)&g):
                pairs.append([i,j,(g&gj).bit_count(),g.bit_count(),gj.bit_count()])
    result={"sample_x":len(xs),"seed":392,"ccz":direct,"pairs":pairs}
    print(json.dumps(result,indent=2))
