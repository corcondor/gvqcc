"""Test the first accepted step at rank 69 against the former dry-weight filter."""
import os,sys,json
from pathlib import Path
root=Path(__file__).resolve().parent.parent
os.environ['ANGLE_PARENT']=str(Path(sys.argv[1]).resolve())
sys.path.insert(0,str(root/'solver'))
from core import candidate,rank,red,bs,add,system
def analyze(k):
 d=json.loads((root/'solver/certs'/f'angle_k_{k}.json').read_text())
 U=d['U81_199']+[d['p1_199'],d['p2_199'],d['p3_199']]
 W=[d[t][i]for i in d['first_gates'] for t in ('hu_199','hv_199')]+d['partial_controls']
 B=bs(U);T=U+[v for v in W if add(B,v)[0]]
 base=len(U)
 U.extend(a&b for a,b in d['stage3'][:69-base])
 a,b=d['stage3'][69-base]
 c=a&b
 assert rank(U)==69 and rank(U+[c])==70 and rank(T+[c])==len(T)==91
 def elem(x,x0,V):return not red(bs(V),x^x0)[0]
 for i,(ca,cb,cc,ka,kb,kc,free,patch) in enumerate(candidate(U,T,U,924000+k*1000+69,d['rows'])):
    if not elem(c,cc,kc):continue
    for x,y in [(a,b),(b,a)]:
        if not elem(x,ca,ka) or not elem(y,cb,kb):continue
        assert patch&free==0 and not (patch&(x^c))
        sup=c&free
        da=len(ka)-rank([z&(sup|patch) for z in ka])
        db=len(kb)-rank([z&sup for z in kb])
        LA,x0=system(ka,sup|patch,c^ca)
        LB,y0=system(kb,sup,c^cb)
        x0^=ca
        y0^=cb
        if da>db:x,y,da,db,LA,LB,x0,y0=y,x,db,da,LB,LA,y0,x0
        dry=free^sup;w=(x&dry).bit_count()
        assert not y&x&dry and w<=min(40,db+22)
        assert elem(x,x0,LA) and elem(y,y0,LB)
        rows=[t&dry&x for t in LB]
        r=rank(rows)
        rr=rank(rows+[y0&dry&x])
        assert r==rr
        return dict(rank=r,augmented_rank=rr,left_nullity=w-r,candidate=i,patched_rows=patch.bit_count(),free=free.bit_count(),support=sup.bit_count(),
                    da=da,db=db,dry_weight=w,old_cap=db+7,new_cap=min(40,db+22),
                    passes_old_weight_filter=w<=db+7)
 raise ValueError(k)
print(json.dumps({k:analyze(k) for k in [1,5,7,11]},indent=2))
