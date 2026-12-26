"""Construct row translations that lose an augmented feature dimension.
A restricted dimension certificate, not a synthesized ANGLE circuit.
"""
from inner import *
import json, random
from pathlib import Path
def anf(row):
    a=row[:]
    for bit in (1,2,4):
        for i in range(8):
            if i&bit:a[i]^=a[i^bit]
    return a

def audit(k,base):
    rng=random.Random(402171+k)
    d0=json.loads((base/f'angle_k_{k}_replay.json').read_text(encoding='utf-8-sig'))
    old,new=word(k-1),word(k)
    words=[v^w for j,(v,w) in enumerate(zip(old,new)) if j%7<6]
    rows=[[sum(((v>>(((r>>4)<<7)+(l<<4)+(r&15)))&1)<<j for j,v in enumerate(words)) for l in range(8)]for r in range(128)]
    def features(z):return (1<<210)|sum((x^z[0])<<(30*j) for j,x in enumerate(z[1:]))
    def cols(w):return [sum((v>>i&1)<<j for j,v in enumerate(w))for i in range(30)]
    h=tuple(zip(*map(anf,rows)))
    one=(1<<128)-1
    # The high-only gates can be retained as far as this prefix on the full rows.
    P=[v&one for v in d0['U81_199'] if v&one]
    F=cols(h[7]); assert rank(F)==30
    # A codimension-one relation must include all fixed high columns.
    for n in range(min(58,len(P)),12,-1):
        basis=orth(P[:n]+F,128)
        if not basis:continue
        best=0
        for _ in range(4000):
            y=apply(basis,rng.getrandbits(len(basis)))
            prev=-1
            while prev<y.bit_count():
                prev=y.bit_count()
                for v in basis:
                    if (v^y).bit_count()>y.bit_count():y^=v
            if y.bit_count()>best.bit_count():best=y
        if best.bit_count()>=94:break
    assert best.bit_count()>=91 and not any((best&v).bit_count()%2 for v in P[:n]+F)
    active=list(ids(best))
    # Solve the shifted quadratic and linear coefficients by stages.
    def move(row,b):
        return [v^(0 if j&b else row[j|b])for j,v in enumerate(row)]
    for trial in range(50):
        cur=[anf(r) for r in rows]
        shifts=[0]*128
        ranks=[]
        for b,wanted in [(1,[6]),(2,[5,4]),(4,[3,2,1])]:
            effects=[1<<90 |sum(cur[r][j|b]<<(30*i)for i,j in enumerate(wanted)) for r in active]
            target=XX(sum(cur[r][j]<<(30*i)for i,j in enumerate(wanted)) for r in active)
            # Solve effects · mask = target. Bit 90 imposes even parity on the translation.
            ranks.append(rank(effects))
            order=active[:];rng.shuffle(order)
            z,m=red(bs([effects[active.index(r)]for r in order]),target)
            if z:break
            for i in ids(m):
                r=order[i];shifts[r]^=b;cur[r]=move(cur[r],b)
        else:break
    assert len(ranks)==3
    shifted=[[row[i^shift]for i in range(8)]for row,shift in zip(rows,shifts)]
    assert list(map(anf,shifted))==cur
    shifts_cols=[sum(((s>>i)&1)<<r for r,s in enumerate(shifts))for i in range(3)]
    W=[[z[j]^z[0] for z in shifted] for j in range(1,8)]
    Wcols=[x for v in W for x in cols(v)]
    assert rank(Wcols+[one])==127
    assert rank(Wcols+shifts_cols+P[:n])==127
    assert not XX(features(shifted[r]) for r in active)
    def oldspan():
        L=[]
        for a,b,s in d0['gates']:
            for low in (a,b):L.append(sum(s<<(30*i) for i in ids(low)))
        assert rank(L)==188
        w=[features(row)^(1<<210) for row in shifted]
        diff=[z^w[0]for z in w[1:]]
        return rank(L+diff)-188
    return dict(bank=k,dependence=hex(best),support=best.bit_count(),initial_high_columns=n,
                independent_high=rank(P[:n]),steps=ranks,translation_by_row=shifts,
                translation_masks=list(map(hex,shifts_cols)),before=rank(list(map(features,rows))),
                combined_after=rank(Wcols+shifts_cols+P[:n]),additional_rank_over_old_tensor_span=oldspan())
if __name__=='__main__':
    base=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[2]/'chemistry-h131-128q-20261224/solver/certs'
    out=[]
    for k in (1,5,7,11):
        a=audit(k,base);print(k,a['support'],a['steps'],a['independent_high'],a['additional_rank_over_old_tensor_span'],file=sys.stderr,flush=True);out.append(a)
    print(json.dumps(out,indent=2))
