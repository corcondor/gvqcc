"""Ranks use the constant as one direction. Simulate the first cut and closure at fixed suffix."""
from pathlib import Path
import sys,os,json,collections
root=Path(__file__).resolve().parents[1]
os.environ['ANGLE_PARENT']=str(Path(sys.argv[1]).resolve())
sys.path.insert(0,str(root/'solver'))
from inner import XX,ids,rank,bs,apply,add,red,word,addresses
from rebuild import preparekill
def cuts(fname):
 d=json.loads(fname.read_text()); k=d['bank']
 def lift(v):
    return sum(1<<a for j in ids(v)for a in d['rows'][j].values())
 F=[lift(v)for v in d['fix14_199']]+addresses[4:7]
 P,Y,Z=[lift(d[f'p{i}_199'])for i in (1,2,3)]
 x,y,z=addresses[4],addresses[5]^Y,addresses[6]^Z
 low=[0]*8
 for a in range(1219):
    val=(x>>a&1)+2*(y>>a&1)+4*(z>>a&1)
    low[val]|=1<<a
 L=[apply(low,i<<1) for i in range(128)]
 A=[(lift(d['hu_199'][i])^L[a],lift(d['hv_199'][i])^L[b]) for i,(a,b,t)in enumerate(d['gates'])]
 def need(o):
    return [w for i in o for w in A[i]]
 first=d['first_gates'];rest=d['ord_full'][len(first):]
 assert first==d['ord_full'][:len(first)]
 H=d['U81_199']+[d[f'p{i}_199']for i in (1,2,3)]+d['partial_controls']
 H+=[d[s][i]for i in first for s in ('hu_199','hv_199')]
 G=bs(F+[lift(v)for v in H]+[x&y,x&z,y&z,x&y&z])
 assert all(not red(G,c)[0]for c in need(first))
 D=F+[P]+need(rest)
 # L=G intersection D. Each next pair already belongs to D. Hence
 # rank(L+pair)-rank(L) = rank(G+pair)-rank(G).
 live=len(G)+rank(D)-rank([r[0]for r in G.values()]+D)
 def peak(i):return live+rank([r[0]for r in G.values()]+list(A[i]))-len(G)
 dist=collections.Counter(peak(i) for i in rest)
 final=[a|(b<<1219) for j,(a,b)in enumerate(zip(word(k),word(k-1)))if j%7<6]
 def close(extra):
    V=F+extra+need(rest[-d['n_tail_keep']:])
    B={}; VV=[v|(v<<1219) for v in V if add(B,v)[0]]
    r=VV[:17]+final+VV[17:]
    try:preparekill(r,47)
    except AssertionError as e:return str(e)
    return f'PASS {len(r)}/{len(r)}'
 return dict(first_rank=len(G),suffix_rank=rank(D),live=live,next_peak=dict(dist),
             chosen_peak=peak(rest[0]),
             closure_with_p1=close([P]),closure_without_p1=close([]))
files=sorted((root/'solver/certs').glob('*.json'))+[root/'proofs/H133_11_free.json']
print(json.dumps({p.stem:cuts(p) for p in files if p.stem.startswith(('angle_','H13','bank'))},indent=2))
