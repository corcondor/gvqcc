"""Verify parity obstructions directly on legal early36 inputs. Python + NumPy + KickMix.
Run from the proofs folder. A compiler is not needed to check any certificate.
Original circuit builder Syed Asad Ali, see ../NOTICE.
"""
import sys,json,hashlib,itertools,math,subprocess,random
from pathlib import Path
import numpy as np
import kickmix
sys.path.insert(0,'../base')
import sym
path=Path('../early36.kmb')
digest=hashlib.sha256(path.read_bytes()).hexdigest()
assert digest=='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
rows=str(kickmix.Circuit.from_file(str(path))).splitlines()[23:]
def basis(xs):
    pivots={}
    for x in xs:
        z=x
        while z and z.bit_length() in pivots:z^=pivots[z.bit_length()]
        if z:
            pivots[z.bit_length()]=z
            yield x
def bits(x):
    return np.unpackbits(np.frombuffer(x.to_bytes((sym.N+7)//8,'little'),'u1'),bitorder='little')[:sym.N]
def integer(v):return int.from_bytes(np.packbits(v,bitorder='little'),'little')
def masks(w,ids):return [integer(bits(x)[ids]) for x in w]
def fixed(q):return q.get(frozenset(),0)
def full(S):
    assert all(not any(x) for x in S.q)
    return [fixed(x) for x in S.q]
def check_parity(inputs,values,targets,desired,degree):
    assert len(inputs)==len(set(inputs)) and min(inputs)>=1 and max(inputs)<=sym.N
    mask=(1<<len(inputs))-1
    assert [v.bit_count()%2 for v in targets]==desired
    # Restriction to the witness rows may lower affine dimension. A basis
    # of those restrictions suffices by multilinearity, including constants.
    vs=list(basis([mask]+values))[1:]
    def count(start,lev,p):
        assert p.bit_count()%2==0
        if lev==0:return 1
        return 1+sum(count(j+1,lev-1,p&vs[j]) for j in range(start,len(vs)))
    num=count(0,degree,mask)
    assert num==sum(math.comb(len(vs),i) for i in range(degree+1))
    return dict(rows=len(inputs),independent_signals=len(vs),monomials=num,parity=desired)
def injective(w):
    q=np.zeros(sym.N,dtype=np.uint64)
    for j,v in enumerate(w):
        if v and j not in (24,31):q|=bits(v).astype('u8')<<j
    q.sort()
    return int(1+np.count_nonzero(q[1:]!=q[:-1]))
def local():
    targets=[24,31];st=sym.State();reports=[]
    for k in [9829,10829,11217,13231]:
        st.apply(rows[st.clock:k]);w=full(st)
        distinct=injective(w);assert distinct==sym.N
        out=dict(cut=k,distinct_without_pair=distinct,tests=[])
        for p in sorted(Path('.').glob(f'{k}_*_d*_*.json')):
            _,_,degree,kind=p.stem.split('_')
            degree=int(degree[1:])
            T=[targets[int(i)] for i in kind]
            certs=json.loads(p.read_text())
            assert len(certs)==len(T)
            log=[]
            for i,inputs in enumerate(certs):
                V=masks(w,np.array(inputs)-1)
                log.append(check_parity(inputs,[v for j,v in enumerate(V) if j not in T],
                           [V[j] for j in T],[int(j==i) for j in range(len(T))],degree))
            out['tests'].append(dict(certificate=p.name,removed=T,degree=degree,checks=log,
                            min_AND=degree+len(T)-1))
        assert len(out['tests'])==3
        out['encoded']=[]
        for j in range(2,7):
            path=Path(f'code{k}_{j}.json')
            certs=json.loads(path.read_text())
            assert len(certs)==(1 if j==2 else 2)
            log=[]
            for i,inputs in enumerate(certs):
                V=masks(w,np.array(inputs)-1)
                a,b=V[24],V[31]
                control=[a^b,a&b,(a&b)^a,(a&b)^b,(a&b)^a^b][j-2]
                remaining=[x for h,x in enumerate(V) if h not in (24,31)]+[control]
                T=[a] if j==2 else [a,b]
                log.append(check_parity(inputs,remaining,T,[int(i==z) for z in range(len(T))],5))
            out['encoded'].append(dict(certificate=path.name,code=['xor','ab','ab+a','ab+b','ab+a+b'][j-2],
                                        degree=5,min_AND=4+len(certs),checks=log))
        reports.append(out)
    return reports
def union_space(ids):
    # Symbolic coins and a restricted set of x. The bit masks of every
    # monomial coefficient span the data of every branch. Enlarge further
    # by permitting even cross-time products of all of these directions.
    oldN,oldALL=sym.N,sym.ALL
    try:
        st=sym.State()
        sym.N=len(ids);sym.ALL=(1<<len(ids))-1;sym.ONE[frozenset()]=sym.ALL
        st.q=[sym.scalar(integer(((ids+1)>>j)&1)) for j in range(22)]+[{} for j in range(14)]
        st.apply(rows[:9829]);w=full(st)
        assert not any({'q24','q31'}&set(row.split()) for row in rows[9829:13231])
        def stream():
            yield sym.ALL
            for j,x in enumerate(st.q):
                if j not in (24,31):yield from x.values()
            for row in rows[9829:13231]:
                try:st.apply([row])
                except ValueError as e:
                    if str(e)!='unclosed condition':raise
                if row.split()[0] in {'CCX','CSWAP','CX','X','SWAP','HMR'}:
                    for j,x in enumerate(st.q):
                        if j not in (24,31):yield from x.values()
            assert st.stack==[sym.ONE]
        return list(basis(stream())),[w[24],w[31]]
    finally:
        sym.N=oldN;sym.ALL=oldALL;sym.ONE[frozenset()]=oldALL
def create(ids,V,T,d):
    n=len(ids)//64
    data=f'{n} {len(V)} {len(T)} {d}\n'.encode()
    data+=b''.join(x.to_bytes((len(ids)+7)//8,'little')[:n*8] for x in V+T)
    out=subprocess.check_output(['./dual'],input=data)
    return [[int(ids[int(i)])+1 for i in row.split()] for row in out.splitlines()]
def cross():
    records=[]
    if '--build-cross' in sys.argv:
        rng=random.Random(4567)
        ids=np.array(list(range(400))+[rng.randrange(16384) for _ in range(1300)]+[rng.randrange(sym.N) for _ in range(20480-1700)])
        ids=np.array(list(dict.fromkeys(ids.tolist())))
        A,Y=union_space(ids)
        assert len(A)==159
    for kind in ('01','0','1'):
        p=Path('cross_'+kind+'.json')
        if '--build-cross' in sys.argv:
            certs=create(ids,A[1:]+[Y[j] for j in range(2) if str(j) not in kind],[Y[int(j)] for j in kind],2)
            p.write_text(json.dumps(certs))
        else:certs=json.loads(p.read_text())
        assert len(certs)==len(kind)
        log=[]
        for i,inputs in enumerate(certs):
            V,T=union_space(np.array(inputs)-1)
            log.append(check_parity(inputs,V+[T[j] for j in range(2) if str(j) not in kind],
                       [T[int(j)] for j in kind],[int(i==j) for j in range(len(kind))],2))
        records.append(dict(certificate=p.name,removed=[[24,31][int(i)] for i in kind],checks=log))
    return records
if __name__=='__main__':
    print(json.dumps(dict(sha256=digest,inputs=sym.N,single_time=local(),
          all_cuts_inclusive=[9829,13231],all_coins=True,cross_time=cross(),status='PASS'),indent=2))
