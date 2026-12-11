#!/usr/bin/env python3
"""Exact refactor of same-target CCX groups through affine wire changes."""
import argparse,hashlib,json,re
from pathlib import Path
from elide import PIN,report
from trace_kmb import km,rotations

def quadratic(a,b,n):
    """Rows of the alternating coefficient matrix of the product."""
    a&=(1<<n)-1;b&=(1<<n)-1
    return [(b if a>>k&1 else 0)^(a if b>>k&1 else 0) for k in range(n)]

def regroup(pairs,n):
    m=[0]*n
    for a,b in pairs:
        m=[u^v for u,v in zip(m,quadratic(a,b,n))]
    # For rank two, a nonzero off-diagonal entry (i,j) gives a factorization
    # as outer products of rows i,j (their alternating pairing is 1).
    products=[]
    while any(m):
        i=next(j for j,r in enumerate(m) if r)
        j=(m[i]&-m[i]).bit_length()-1
        a,b=m[i],m[j]
        products.append((a,b))
        m=[u^v for u,v in zip(m,quadratic(a,b,n))]
    if len(products)>=len(pairs):return None
    def evaluate(x):
        return sum(((a&x).bit_count()&1)*((b&x).bit_count()&1) for a,b in pairs)&1
    def linear_residual(x):
        s=evaluate(x)
        for a,b in products:
            s^=((a&x).bit_count()&1)*((b&x).bit_count()&1)
        return s
    c=linear_residual(1<<n)
    linear=sum((linear_residual((1<<n)|(1<<k))^c)<<k for k in range(n))
    return products,c,linear

def synthesis(t,a,c,d,n):
    out=[]
    for mx,my in a:
        # Pick two pivots with an invertible 2-by-2 matrix. The rows from
        # regroup have cross-pivots (one is set alone in each column).
        ix=next(j for j in range(n) if mx>>j&1 and not my>>j&1)
        iy=next(j for j in range(n) if my>>j&1 and not mx>>j&1)
        compute=[(j,ix) for j in range(n) if mx>>j&1 and j!=ix]
        compute += [(j,iy) for j in range(n) if my>>j&1 and j!=iy]
        assert all(i!=t and j!=t for i,j in compute) and len({ix,iy,t})==3
        out += [f'CX q{i} q{j}' for i,j in compute]+[f'CCX q{ix} q{iy} q{t}']+[f'CX q{i} q{j}' for i,j in reversed(compute)]
    if c:out.append(f'X q{t}')
    out += [f'CX q{j} q{t}' for j in range(n) if d>>j&1]
    return out

def plan(lines,n):
    extended=n+322
    depth=0; candidates=[]
    for i,l in enumerate(lines):
        if l.startswith('PUSH_CONDITION'):depth+=1
        if l=='POP_CONDITION':depth-=1
        p=l.split()
        if depth or p[0]!='CCX' or len(p)!=4:continue
        a,b,t=map(lambda q:int(q[1:]),p[1:])
        v=[1<<j for j in range(n)]; serial=n; pair=[(v[a],v[b])]; inds=[i]
        for j in range(i+1,min(i+161,len(lines))):
            raw=lines[j];op,*arg=raw.split();q=[int(s[1:]) for s in arg if re.fullmatch(r'q\d+',s)]
            if op in ('PUSH_CONDITION','POP_CONDITION'):break
            guarded='if' in arg
            if op=='CCX' and len(arg)==3 and q[-1]==t:
                u,w,_=q
                if u==t or w==t:break
                inds.append(j);pair.append((v[u],v[w]))
                result=regroup(pair,extended)
                if result is not None and not result[2]>>n and all(not (a|b)>>n for a,b in result[0]):
                    replacement=synthesis(t,*result,n)
                    candidates.append((tuple(inds),replacement,len(inds)-len(result[0])))
                continue
            if t in q:break
            if not guarded and op=='X':v[q[0]]^=1<<extended
            elif not guarded and op=='CX':v[q[1]]^=v[q[0]]
            elif not guarded and op=='SWAP':v[q[0]],v[q[1]]=v[q[1]],v[q[0]]
            elif not guarded and op in ('HMR','R'):v[q[0]]=0
            elif op in ('CCX','CSWAP','X','CX','SWAP','HMR','R'):
                # Treat nonlinear changes on other wires as opaque inputs.
                # Only accept a final polynomial completely independent of them.
                affected=q[-2:] if op in ('CSWAP','SWAP') else q[-1:]
                for index in affected:v[index]=1<<serial;serial+=1
            elif op not in ('NEG','Z','CZ','Z_POW','CCZ','BIT_INVERT'):break
    seen=set(); selected=[]
    for inds,repl,gain in sorted(candidates,key=lambda x:(-x[2],len(x[1]),x[0])):
        if any(j in seen for j in range(inds[0],inds[-1]+1)):continue
        seen.update(range(inds[0],inds[-1]+1));selected.append((inds,repl,gain))
    return selected
def main(src,out):
    assert hashlib.sha256(src.read_bytes()).hexdigest()==PIN
    c=km.Circuit.from_file(str(src));ls=str(c).splitlines()
    sel=plan(ls,c.num_qubits)
    out.mkdir(exist_ok=True,parents=True)
    print('selected',[(x,z) for x,_,z in sel],flush=True)
    data=dict(parent=PIN,windows=[dict(removed=ins,emitted=rep,saved_paid=gain) for ins,rep,gain in sel],checks={})
    if sel:
        start={ins[0]:rep for ins,rep,_ in sel}; omit={i for ins,_,_ in sel for i in ins}
        updated=[s for i,l in enumerate(ls) for s in (start.get(i,[]) if i in omit else [l])]
        d=km.Circuit('\n'.join(updated)+'\n');dst=out/'factored.kmb';d.to_file(dst,format='kmb')
        dl=str(d).splitlines()
        data.update(sha256=hashlib.sha256(dst.read_bytes()).hexdigest(),width=d.num_qubits,rotations=len(rotations(dl)),paid_reduction=sum(g for _,_,g in sel))
        for seed in (61,503):
            a,*_,sa=report(c,ls,seed,None);b,*_,sb=report(d,dl,seed,None)
            assert not (a!=b).any() and sb['input_restored'] and sb['ancilla_clean']
            assert abs(sa['paid_mean']-sb['paid_mean']-data['paid_reduction'])<1e-9
            data['checks'][seed]=dict(before=sa,after=sb,phase_differences=0)
    (out/'factored.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();main(a.parent,a.out)
