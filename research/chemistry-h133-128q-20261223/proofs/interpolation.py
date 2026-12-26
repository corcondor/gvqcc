"""Verify the admissible short interpolations and selected changes. No sampling."""
import json,sys,os,collections,math
from pathlib import Path
root=Path(__file__).resolve().parents[1]
os.environ['ANGLE_PARENT']=str(Path(sys.argv[1]).resolve())
sys.path.insert(0,str(root/'solver'))
from inner import word,rank,apply,addresses
def check(k):
 src=root/'initial'/f'run_{k}'
 old=json.loads((src/'new.json').read_text())
 bank=json.loads((root/'solver/certs'/f'angle_k_{k}.json').read_text())
 options=json.loads((src/'choices.rows').read_text())
 F=(1<<130)-1
 h=bank['H_199'][:130]
 assert all(x&F==1<<i for i,x in enumerate(h))
 assert old['rows']==bank['rows'] and old['gates']==bank['gates']
 assert bank['U81_199'][:64]==old['U81_199'] and len(old['U81_199'])==64
 assert bank['vchain']==old['vchain']
 assert len(options)==87
 trans=lambda V,r:sum(((v>>r)&1)<<i for i,v in enumerate(V))
 high=old['U81_199']+old['vchain']
 y=[a^b for j,(a,b)in enumerate(zip(word(k),word(k-1))) if j%7<6]
 add=bank['U81_199'][64:] if k!=7 else [a&b for a,b in bank['stage3'][:2]]
 assert len(add)==2
 shift=[]
 for z in add:
    diff=z^apply(h,z&F)
    assert diff in (0,bank['p1_199'])
    shift.append(int(diff!=0))
 add=[z^(m*bank['p1_199']) for z,m in zip(add,shift)]
 totals=[0,0,0,0];changed=0;single=0;counts=[];frozen=0
 for r in range(132,219):
    row=bank['rows'][r]
    a0=trans(old['H_199'][:130],r)
    a1=trans(h,r)
    allowed=options[str(r)]
    assert a0 in allowed and a1 in allowed
    changed+=int(a0!=a1)
    single+=int(len(allowed)==1)
    common=0
    for t in allowed:
        assert t&F==t
        consistent=lambda v:((v&t).bit_count()^(v>>r))&1==0
        assert all(map(consistent,high))
        for j,jd in row.items():
            l=int(j)
            ans=sum((((v&t).bit_count()^(bank['coeff_L']>>(7*i+l-1) if l else 0))&1)<<i for i,v in enumerate(bank['coeff_H_199']))
            for u,v,(p,q,b)in zip(bank['hu_199'],bank['hv_199'],bank['gates']):
                if ((u&t).bit_count()^((p<<1)>>l))&((v&t).bit_count()^((q<<1)>>l))&1:ans^=b
            assert ans==trans(y,jd)
        u,v=map(consistent,add)
        totals[0]+=1;totals[1]+=u;totals[2]+=v;totals[3]+=u*v
        if t==a0 and not (u and v):frozen+=1
        common+=u*v
        if t==a1:assert u and v
    assert common
    counts.append(common)
 assert changed==frozen
 p=bank['p1_199']
 lift=lambda z:sum(1<<a for r,row in enumerate(bank['rows'])if z>>r&1 for a in row.values())
 assert lift(p)==addresses[10]&~(lift(bank['fix14_199'][9])&addresses[2])
 return dict(original_U=64,initial_rows=132,variable_rows=87,single_choice_rows=single,changed=changed,
             incompatible_old=frozen,common_hist=dict(sorted(collections.Counter(counts).items())),independent_combinations=math.prod(counts),shifts_by_p1=shift,allowed=totals[0],first=totals[1],second=totals[2],joint=totals[3])
print(json.dumps({k:check(k)for k in (1,5,7,11)},indent=2))
