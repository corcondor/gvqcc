"""Full data-layout equivalence through free erasures only.
Original builder Syed Asad Ali. See NOTICE.
"""
from layout import *
import kickmix,numpy as np,sym,hashlib
from itertools import permutations
from functools import lru_cache
PARENT=ROOT/'joined_merged36.kmb'
SHA='64a11e7c7a6a66aae1269f7c672072a0f3c2e1b596d9c76fbbfb90a9c90e7533'
def project(s):
    w=np.zeros(sym.N,dtype='u4')
    for j,i in enumerate(INPUT[1:]):
        assert all(not key for key in s.q[i])
        bits=s.q[i].get(frozenset(),0)
        col=np.unpackbits(np.frombuffer(bits.to_bytes((sym.N+7)//8,'little'),dtype='u1'),bitorder='little')[:sym.N]
        w|=col.astype('u4')<<j
    return w
def load():
    assert hashlib.sha256(PARENT.read_bytes()).hexdigest()==SHA
    t=str(kickmix.Circuit.from_file(str(PARENT))).splitlines()[23:]
    s=sym.State();s.apply(t[:LO])
    u=s.fork();u.apply(t[LO:HI],True)
    assert not u.sign and not u.rot and len(u.hmr)==len(set(u.hmr))
    for i in range(36):
        if i not in INPUT:assert s.q[i]==u.q[i]
        if i in SPARE:assert not s.q[i]
    a,b=project(s),project(u)
    x=np.array([v[1] for v in data],dtype='u4')
    y=np.array([v[2] for v in data],dtype='u4')
    witness=np.array([v[0]-1 for v in data],dtype='u4')
    assert (a[witness]==x).all() and (b[witness]==y).all()
    assert len(np.unique(x))==len(np.unique(y))==len(np.unique(a))==768
    lut=np.full(2048,-1,dtype=int);lut[x]=np.arange(768)
    ind=lut[a]
    assert np.all(ind>=0) and (b==y[ind]).all()
    def lift(v):
        bs=np.unpackbits(np.frombuffer(v.to_bytes(96,'little'),dtype='u1'),bitorder='little')
        return sym.scalar(int.from_bytes(np.packbits(bs[ind],bitorder='little'),'little'))
    print('parent',SHA,'prefix end',LO,'suffix start',HI)
    print('inputs',sym.N,'in/out pairs',len(x),'unchanged outside wires',36-len(PHYS))
    return t,s,u,list(map(lift,VAL))
def check_layout(t,s,u,v,ops,m,complete=False):
    a=s.fork();a.apply(ops,True)
    assert len(a.hmr)==len(set(a.hmr)) and not a.sign and not a.rot
    bad={k for k in a.bits.keys()|u.bits.keys() if a.bits.get(k)!=u.bits.get(k)}
    assert not bad.intersection(' '.join(t[HI:]).split())
    for i in range(36):
        if i not in PHYS:assert a.q[i]==s.q[i]==u.q[i]
    assert len(set(m.values()))==len(m)
    assert all(a.q[h]==v[k] for k,h in m.items())
    assert all(not a.q[h]for h in free(m))
    if complete:
        assert set(m)==set(EXIT)
        a.apply(finish(m),True)
        assert a.q==u.q and a.sign==u.sign and a.rot==u.rot
    return a
def examine_orders():
    s,m,spares=make(())
    @lru_cache(None)
    def orders(rem=()):
        ret=[];M={k:v for k,v in m.items() if k not in rem}
        for j in sorted(M):
            if j in EXIT:continue
            try:erase_sign(dict(M),j,1)
            except ValueError:continue
            ret+=[(j,)+z for z in orders(tuple(sorted(rem+(j,))))]
        return ret or [()]
    L=orders()
    print('B10 then B21 first, maximal free prefixes by length',sorted(Counter(map(len,L)).items()))
    assert len(L)==280 and max(map(len,L))==5
    best={}
    for a in L:
        if len(a)==5:
            remain=tuple(sorted(set(m)-set(EXIT)-set(a)))
            best.setdefault(remain,a)
    print('maximal length 5, distinct sets',len(best))
    for k,w in sorted(best.items()):print('remaining',k,'free order',w)
    found=[]
    for order in permutations([1,3,9,21]):
        try:make(order)
        except ValueError:continue
        found.append(order)
    print('free orders using 1,3,9 and overwrite 21',found)
    assert found==[(1,3,9,21),(1,3,21,9),(3,1,9,21),(3,1,21,9)]
    return best
def run():
    best=examine_orders()
    t,s,u,v=load()
    ops,mp=to20()
    st=check_layout(t,s,u,v,ops,mp)
    assert len(mp)==20 and len(set(mp.values()))==20
    for k,h in mp.items():assert st.q[h] and h in PHYS
    print('20-wire peak, used',len(mp),'data CCX',sum(x.startswith('CCX')for x in ops))
    for order in [(),(1,3,21,9),*sorted(best.values())]:
        ops,m,sp=make(order)
        check_layout(t,s,u,v,ops,m)
        assert set(EXIT)<=set(m) and m[21]==27 and 8 not in m
        n=sum(x.startswith(('CCX','CCZ','CSWAP')) for x in ops)
        assert n==11
        print('order',order,'ops',len(ops),'paid',n,'spare',sp,'remaining',sorted(set(m)-set(EXIT)))
    ops,m,sp=make()
    for k,v0 in list(m.items()):
        if k not in EXIT:del m[k]
    # Rotor check for the final wire permutation only. Its unused inputs are
    # assumed to have been reset by the eventual correction circuit.
    temp=s.fork()
    for j in PHYS:temp.q[j]={}
    for k,w in m.items():temp.q[w]=v[k]
    temp.apply(finish(m),True)
    assert temp.q==u.q
    print('PASS prefix data + measured signs for every input and all measurement assignments')
    print('Remaining directions still live. No completed KMB or end-to-end score here.')
if __name__=='__main__':run()
