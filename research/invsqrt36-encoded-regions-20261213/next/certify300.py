"""Restricted no-profit proof. Read FAMILIES_JA.md for the precise assumptions.
Combine capacity, degree-two hulls, kernel subspaces, and a two-product test.
Run after spans.py, hull.py, decode.py. See run.sh for C++ build commands.
"""
from checkgroup import *
from decode import bits,rank,no_affine
import last14,quad22
def close22(st,info,z,d):
    # The final product in any nonquadratic two-AND formula implies a
    # rank-two identity whose derivative along the erased direction is nonzero.
    assert d==[6,10,11,13,17,28] and len(z)==6
    left=info['remaining']
    vv=[[d[j] for j in bits(x)] for x in left]
    assert len(vv)==8 and all(10 in w for w in vv)
    hits=[]
    for w in vv:
        tested=[]
        for mask in range(1,1<<len(z)):
            R=set()
            for j in bits(mask):R^=set(map(tuple,z[j]))
            if rank(R)!=2:continue
            v=0
            for i,j in R:
                if i in w:v^=1<<j
                if j in w:v^=1<<i
                if i in w and j in w:v^=1<<36
            if v:
                # Thus any two-product decoder is at most quadratic on the q29=0 slice.
                assert R=={(28,29)} and v==1<<29
                tested.append(sorted(R))
        hits.append(dict(direction=w,rank2_nonzero_derivative=tested))
    q=quad22.quad(st,vv)
    assert all(y['excluded'] for y in q)
    return dict(candidates=hits,degree_two_on_q29_zero=q)
def main():
 s,edits,gains=problem();st=sym.State()
 wins=json.load(open('spans.json'))['records']
 hull=json.load(open('hull.json'))['exits']
 dec=json.load(open('decode.json'))['quadratic_possible']
 assert len(wins)==300 and len(dec)==8
 assert all(no_affine(y['ker']) for y in hull)
 assert all(r['gross']==0.5 for r in dec)
 checks=[];found={};seen=set()
 for r in wins:
    pair=r['first'],r['last'];assert pair not in seen;seen.add(pair)
    if not r['capacity']:found[pair]='capacity'
    elif r['gross_saving']<=1:found[pair]='no_affine'
    elif r['gross_saving']<=2:
        assert list(pair) not in [t['span'] for t in dec]
        found[pair]='no_quadratic'
 for j,(a,b,_) in enumerate(edits,1):
    win=[u for u in wins if u['last']==j and u['capacity'] and u['gross_saving']>2]
    if not win:continue
    st.apply(s[st.clock:b]);v=pack(st)
    W=[l for l in range(36) if st.q[l]]
    assert hull[j-1]['end']==b
    plans=[(-1,16,811)]
    if j in (10,11,12,13):plans.append(({10:0,11:2,12:2,13:0}[j],17,1400+j))
    if j==12:plans.extend([(3,17,8937),(5,17,1412)])
    for u,k,seed in plans:
        d=win[u]['dormant']
        sub=[r for r in win if set(r['dormant'])<=set(d) and (r['first'],j) not in found]
        if not sub:continue
        ok,rec=cluster(v,d,W,k,seed,3000000000)
        res=check(d,ok,sub)
        for e in res:
            if not e['unresolved']:found[e['first'],j]='subspace'
        checks.append(dict(last=j,coordinate_wires=d,basis=rec,tests=res))
        if j==22:
            assert len(res)==1 and res[0]['first']==18 and res[0]['gross']==3
            special=close22(st,res[0],hull[21]['ker'],d)
            found[18,22]='factor_and_slice'
    print('endpoint',j,'settled',len(found),file=sys.stderr,flush=True)
 extra=last14.run()
 for r in wins:
    pair=r['first'],r['last']
    if pair in found:continue
    assert pair[1]==14 and pair[0] in (3,4,5)
    u=sum(1<<extra['quiet'].index(i) for i in r['dormant'])
    assert u<64
    for it in extra['noncolliding_or_untested']:
        if it['d']&u==it['d']:
            assert not it['unresolved'] and it['at_least']>=r['gross_saving']
    found[pair]='cosets14'
 assert len(found)==300
 from collections import Counter
 return dict(parent=SHA,inputs=sym.N,spans=len(found),scope='One reused wire, same affine quotient of dormant wires, separate full decoder at span exit. No claim for interleaved arithmetic.',summary=Counter(found.values()),
    classification=[[a,b,found[a,b]] for a,b in sorted(found)],checks=checks,extra14=extra,special22=special,status='PASS')
if __name__=='__main__':print(json.dumps(main(),indent=1))
