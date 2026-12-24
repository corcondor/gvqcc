"""Verify the folded table and the first high products. No resource score."""
from pathlib import Path
import json,sys
from inner import M,word,rank,XX,ids,addresses,apply
here=Path(__file__).resolve().parent
base=Path(sys.argv[1]) if len(sys.argv)>1 else here.parents[1]/'chemistry-h131-128q-20261224/solver/certs'
def check(bank):
    src=json.loads((base/f'angle_k_{bank}_replay.json').read_text(encoding='utf-8-sig'))
    f=json.loads((here/f'fold{bank}.json').read_text())
    short=list(map(lambda s:int(s,16),json.loads((here/f'lift{bank}.json').read_text())))
    tr=next(z for z in json.loads((here.parent/'analysis/translate.json').read_text()) if z['bank']==bank)
    assert len(short)==99 and f['bank']==bank
    assert f['translation']==tr['translation_by_row'] and f['relation']==tr['dependence']
    d=int(f['relation'],16)
    hi=[int(x,16)for x in f['high_vu']]
    lin=[int(x,16)for x in f['constant_high']]
    trans=[sum((s>>j&1)<<r for r,s in enumerate(f['translation']))for j in range(3)]
    assert trans==[int(x,16) for x in tr['translation_masks']]
    gates=f['gates']
    assert len(hi)==188 and len(gates)==94 and len(lin)==30
    assert rank([sum(t<<(30*i)for i in ids(q))for a,b,t in gates for q in (a,b)])==188
    groups=[{int(l):a for l,a in t.items()}for t in src['rows']]
    assert len(groups)==227 and sorted(y for g in groups for y in g.values())==list(range(1219))
    assert all(len(g)==8 for g in groups[:128])
    def lift(v):
        return sum(1<<a for i in ids(v) for a in groups[i].values())
    def extend(x):
        assert x.bit_length()<=128 and (x&d).bit_count()%2==0
        return x|sum(((x&m).bit_count()&1)<<(128+i) for i,m in enumerate(short))
    def ev(x):return lift(extend(x))
    one=(1<<128)-1
    A=src['U81_199'][:]
    assert list(map(lift,A[:14]))==[M]+addresses[:4]+addresses[7:]+[word(bank)[i]^word(bank)[i-1]for i in range(6,35,7)]
    cold=tr['initial_high_columns']+1
    for j,(a,b,x) in enumerate(src['U144_gates'][:cold-14],14):
        assert apply(A[:j],a)&apply(A[:j],b)==x==A[j]
    assert all(extend(x&one)==x for i,x in enumerate(A[:cold])if i!=8)
    assert all(extend(x)==x for x in trans)
    a10=addresses[10]
    parts=[a10,a10&addresses[5],a10&addresses[6]]
    full=[one]+hi+lin+trans+[v&one for v in A[:cold]]
    assert rank(full)==127
    assert rank([ev(y)for y in full]+parts)==130
    low=[addresses[4]^ev(trans[0]),addresses[5]^parts[1]^ev(trans[1]),addresses[6]^parts[2]^ev(trans[2])]
    lab=[sum(((x>>a)&1)<<i for i,x in enumerate(low))for a in range(1219)]
    assert all(lab[a]==l^(f['translation'][r] if r<128 else 0) for r,g in enumerate(groups) for l,a in g.items())
    unit=[sum(1<<a for a,x in enumerate(lab)if x==j) for j in range(1,8)]
    assert rank([ev(y)for y in full]+parts+unit)==137
    L=int(f['constant_low'],16)
    result=[ev(w)^apply(unit,sum((L>>(30*i+j)&1)<<i for i in range(7))) for j,w in enumerate(lin)]
    for i,(u,v,s)in enumerate(gates):
        x=(ev(hi[2*i+1])^apply(unit,u))&(ev(hi[2*i])^apply(unit,v))
        for j in ids(s):result[j]^=x
    old=word(bank-1);new=word(bank)
    assert result==[x^y for i,(x,y)in enumerate(zip(old,new))if i%7<6]
    assert all((old[i]^old[i-1])==(new[i]^new[i-1]) for i in range(6,35,7))
    # With all seven low monomials live, a 35-product opening needs at most 92 high dimensions.
    first=[ev(x) for x in hi[:70]]
    required=rank(list(map(lift,A[:cold]))+parts+list(map(ev,trans))+first)
    return dict(bank=bank,addresses=1219,verified_output_bits=30*1219,full_high_dimension=127,
                high_dimension=130,mixed_products=94,verified_prefix_dimension=cold,
                trial_first_35_high_rank=required,available_with_seven_low=92,
                status="TABLE_ONLY")
if __name__=='__main__':
    print(json.dumps([check(k)for k in (1,5,7,11)],indent=2))
