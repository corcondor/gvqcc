"""Counterfactual first uses of q24 and q31 of Syed Asad Ali's InvSqrt.
Invoke with python mask.py > result.json. See README.md.
"""
import sys, tempfile, itertools, json, hashlib, subprocess
from pathlib import Path
from functools import reduce
from operator import or_
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'longadder'))
from long import EARLY, SHA, kickmix, sym
assert hashlib.sha256(EARLY.read_bytes()).hexdigest()==SHA
ops=str(kickmix.Circuit.from_file(str(EARLY))).splitlines()[23:]
N=sym.N
A=sym.ALL
def const(v):
    assert not any(v)
    return v.get(frozenset(),0)
def union(lst):
    return reduce(or_,lst,0)
def mask_counts(v):
    return {'+'.join(sorted(str(k[0]) if type(k)==tuple else k for k in m)) or '1':n.bit_count()
            for m,n in v.items()}
def specialize(v,key,val):
    out={}
    for m,n in v.items():
        if key in m and not val:continue
        out=sym.add(out,{m-{key}:n})
    return out
def bits(v):
    return np.unpackbits(np.frombuffer(v.to_bytes((N+7)//8,'little'),dtype='u1'),bitorder='little',count=N)
def firstuse(X,z,end):
    # Take derivatives with only the stale bit replaced, independently of its old value.
    L,R=X.fork(),X.fork()
    L.q[z]={};R.q[z]=sym.ONE
    start=X.clock
    rotations={}
    for i in range(start,end):
        if ops[i].startswith('Z_POW'):
            cmd,_,b=ops[i].partition(' if ')
            idx=int(cmd.split()[1][1:])
            delta=sym.add(L.q[idx],R.q[idx])
            if b:delta=sym.mul(delta,L.bits[b])
            rotations[i]=delta
            L.clock+=1;R.clock+=1
            continue
        if i==start or ops[i-1].startswith('Z_POW'):
            j=i
            while j<end and not ops[j].startswith('Z_POW'):j+=1
            for side in (L,R):side.apply(ops[i:j],True)
    assert L.clock==end
    data={i:sym.add(a,b)for i,(a,b)in enumerate(zip(L.q,R.q))if i!=z and a!=b}
    sign=sym.add(L.sign,R.sign)
    def supports(b=None):
        def spec(f):return f if b is None else specialize(f,'coin_b1384',b)
        d=union(union(spec(f).values())for f in data.values())
        p=union(spec(sign).values())
        r=union(union(spec(f).values())for f in rotations.values())
        return {'data':d.bit_count(),'sign':p.bit_count(),'rotation':r.bit_count(),'free':(A^(d|p|r)).bit_count()}
    out={'from':start,'end':end,'ignore_wire':z,'D_data':{i:mask_counts(v)for i,v in data.items()},
         'D_sign':mask_counts(sign),'D_rotation':{i:mask_counts(v)for i,v in rotations.items()},'any':supports()}
    if start<=13368<end:out['b1384']=[supports(0),supports(1)]
    return out
def collision(q,c,d):
    # Distinct x in D for which no H on the available wires can satisfy both.
    ids=bits(d).nonzero()[0]
    word=np.zeros(len(ids),dtype=np.uint64)
    for x in q:word=(word<<1)|bits(x)[ids]
    order=word.argsort(kind='stable');w=word[order];t=bits(c)[ids[order]]
    ix=np.flatnonzero((w[1:]==w[:-1])&(t[1:]!=t[:-1]))
    if ix.size:return (ids[order[ix[0]:ix[0]+2]]+1).tolist()
def rank(q,c,d):
    ids=bits(d).nonzero()[0]
    sel=np.random.default_rng(13384).choice(ids,16384,replace=False)
    def at(x):
        return int.from_bytes(np.packbits(bits(x)[sel],bitorder='little'),'little')
    def basis_add(v,j,B,insert=True):
        while v:
            k=v.bit_length()
            if k not in B:
                if insert:B[k]=(v,j)
                return None
            a,b=B[k];v^=a;j^=b
        return j
    ones=(1<<16384)-1
    B={}
    basis_add(ones,1<<36,B)
    independent=[at(x)for i,x in enumerate(q)if x and basis_add(at(x),1<<i,B)==None]
    y=at(c)
    rel=basis_add(y,0,B,False)
    if rel is not None:
        v=0;src=[]
        for i,x in enumerate(q+[A]):
            if rel>>i&1:v^=x;src.append(i)
        assert not (v^c)&d
        return {'affine_XOR':src,'checked_inputs':N}
    col=[ones]+independent
    for k in (2,3):
        for t in itertools.combinations(independent,k):
            col.append(reduce(int.__and__,t))
    def project(col):
        col=col+[y]
        data=(str(len(col))+'\n').encode()+b''.join(x.to_bytes(2048,'little')for x in col)
        vals=list(map(int,subprocess.check_output([exe],input=data).split()))
        return vals[0],vals[-1]
    r,t=project(col)
    extra={}
    if len(independent)<=25:
        col.extend(reduce(int.__and__,v)for v in itertools.combinations(independent,4))
        r4,t4=project(col)
        extra={'quartic_rank':r4,'quartic_with_target':t4}
    return {'sample_X_sha256':hashlib.sha256((sel+1).astype('<u4').tobytes()).hexdigest(),
            'affine_rank':len(B),'cubic_rank':r,'with_target':t,**extra}
def test(q,z,d,omit=(),mix=()):
    q=q.copy()
    c=q[z];q[z]=0
    for i in omit:q[i]=0
    for i in mix:q[i]^=c
    return {'z':z,'omit':omit,'mix':mix,'mask':d.bit_count(),'masked_target':(d&c).bit_count(),
            'collision':collision(q,c,d),**rank(q,c,d)}
def main():
    Z=sym.State()
    def advance(t):
        Z.apply(ops[Z.clock:t]);return Z
    rows={};diff=[]
    for z,t,ends in [(24,13231,[13248,13331,13368,13383,13386,13436,13473,13981]),(31,14001,[14015,14051])]:
        advance(t)
        for end in ends:
            diff.append(firstuse(Z,z,end))
        if z==24:
            q0=list(map(const,Z.q))
            q=list(map(const,advance(13246).q))
            d1=q[15];c1=q[24]
            assert c1==q0[24]^q0[26]^A and d1==(A^q0[6])&q0[5]&(A^q0[10])&q0[26]
            rows['13246']=[test(q,z,d1,omit)for omit in [(),(31,)]]
            q=list(map(const,advance(13333).q))
            q[20]^=q[24]  # undo 13331, observe masked controlled input, omit its fanout
            d2=q[9]
            assert q[24]==A^c1
            rows['13333']=[test(q,z,d2)]
            assert d1|d2==A
            rows['13246_or_13333']=[test(q0,z,d1|d2)]
            advance(13384)
            # Direct conditional substitute. Preceding and following states coincide.
            old,new=Z.fork(),Z.fork()
            assert ops[13384]=='CCX q20 q24 q15'
            old.apply(ops[13384:13386],True)
            new.apply(['CCX q20 q24 q15 if b1384','BIT_INVERT b1384',
                       'CCX q20 q9 q15 if b1384','BIT_INVERT b1384',ops[13385]],True)
            assert (old.q,old.bits,old.sign,old.rot,old.hmr)==(new.q,new.bits,new.sign,new.rot,new.hmr)
            for val in (0,1):
                q=[const(specialize(v,('b1384',13369),val))for v in Z.q]
                rows['13384_b1384='+str(val)]=[test(q,z,q[20])]
        else:
            q0=list(map(const,Z.q))
            q=list(map(const,advance(14011).q))
            assert q[31]==q0[31]^q0[7]^A and q[26]==q0[26]^q0[7]^A
            for tt,v in [(14001,q0),(14011,q)]:
                rows[str(tt)]=[test(v,z,q[26],(),mix)for mix in [(),(17,28),(13,17,28)]]
    return {'sha256':SHA,'13384_substitution':'PASS, 1 paid on either branch','derivatives':diff,'tests':rows}
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'proj'
        subprocess.check_call(['g++','-O3','-march=native','-DTAIL=1',str(ROOT/'pair/project.cpp'),'-o',str(exe)])
        print(json.dumps(main(),indent=2,sort_keys=True))
