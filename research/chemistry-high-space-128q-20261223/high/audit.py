"""Verify all active coordinates, each generated product and the merged-fiber obstruction."""
import json,subprocess
from inner import *
src=Path(__file__).resolve().parent
def run(name):
    f=src/'certs'/(name+'.json')
    d=json.loads(f.read_text())
    U=d['U81_199'][:]
    P=[d['p1_199'],d['p2_199'],d['p3_199']]
    assert U[:13]==d['fix14_199'] and P[0]==sum(1<<i for i in range(128,227))
    for i,(a,b,_) in enumerate(d['U144_gates']):
        x,y=d.get('lifts',[(0,0)]*len(U))[i]
        assert a.bit_length()<=13+i and b.bit_length()<=13+i
        assert U[13+i]==(apply(U,a)^(x*P[0]))&(apply(U,b)^(y*P[0]))
    def lift(v):
        return sum(1<<a for i in ids(v) for a in d['rows'][i].values())
    assert lift(P[0])==addresses[10] and lift(P[1])==addresses[10]&addresses[5] and lift(P[2])==addresses[10]&addresses[6]
    U.extend(P)
    C=[d[k][g]for g in d['first_gates']for k in ('hu_199','hv_199')]+d['partial_controls']
    B=bs(U)
    T=U+[w for w in C if add(B,w)[0]]
    assert len(T)==90 and rank(T)==90 and rank(d['H_199']+T)==d['dimH']==131
    if 'stage3' in d:
        seq=d['stage3']
        base=json.loads((src/'certs'/'h3_1.json').read_text())
        assert all(d[k]==v for k,v in base.items())
        extra=d['aux_start']
    else:
        seq=json.loads(Path(str(f)+'.pairs').read_text())
        extra=-1
    n=len(U)
    for i,(a,b) in enumerate(seq):
        assert rank(U+[a,b])==len(U) and rank(U+[a&b])==len(U)+1
        if extra==i:
            assert red(bs(T),a&b)[0]
            T.append(a&b)
        assert not red(bs(T),a&b)[0]
        U.append(a&b)
    if extra==-1:
        result=subprocess.run([sys.executable,'-B',src/'emit.py',str(d['bank']),f,'--plan'],capture_output=True,text=True,check=True)
        plan=[l for l in result.stdout.splitlines() if l.startswith('cut ')]
    else:plan=None
    groups={}
    for i,row in enumerate(d['rows']):
        v=row['0']&~0x470
        groups[v]=groups.get(v,0)|(1<<i)
    G=[v for v in groups.values() if v.bit_count()>1]
    def delta(x):return XX(g&(x^(-bool(x&g&-g)))for g in G)
    J=[w for w,_ in bs(map(delta,U)).values()]
    report=dict(bank=d['bank'],T=len(T),U0=n,U=len(U),control_rank=rank(C),merged_groups=len(G),
                dU=len(J),dT=rank(list(map(delta,T))),cuts=plan,extra=extra!=-1)
    if len(J)>6:return report
    dt=[delta(t) for t in T]
    # Products of arbitrary block constants are included in the relaxation.
    assert rank(U+[v for v in T if not delta(v)])==len(U)
    counts=[0,0,0];sol=[0,0,0];outside=[0,0,0]
    vectors=[apply(J,i)for i in range(1<<len(J))]
    todo=[(0,0)]+[(a,0)for a in vectors[1:]]+[(vectors[i],vectors[j])for i in range(1,len(vectors))for j in range(i+1,len(vectors)) if j<(i^j)]
    for a,b in todo:
        r=int(bool(a))+int(bool(b));counts[r]+=1
        W={}
        for g in G:
            add(W,a&g);add(W,b&g)
        X=[]
        for t,y in zip(T,dt):
            z,m=add(W,y,t)
            if not z:X.append(m)
        z,m=red(W,a&b)
        if z:continue
        sol[r]+=1
        outside[r]+=int(rank(U+X+[m])>len(U))
    assert not any(outside)
    return dict(report,classes=counts,solvable_relaxation=sol,independent=outside)
if __name__=='__main__':
    print(json.dumps({n:run(n) for n in ('cut_1','cut_5','plus_1','plus_11','h3_1','partial71')},indent=2))
