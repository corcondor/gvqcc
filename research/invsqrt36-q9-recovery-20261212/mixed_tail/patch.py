import sys,json,kickmix
from pathlib import Path
ROOT=next(d for p in Path(__file__).resolve().parents for d in (p,p/'paper') if (d/'joint'/'joint.py').exists())
sys.path.insert(0,str(ROOT/'joint'))
from joint import factor,sym,EARLY
s=str(kickmix.Circuit.from_file(str(EARLY))).splitlines()[23:]
R=json.load(open('full.json'))
def P(t,k,extra=[]):
 r=next(x for x in R if x['cut']==t and x['target']==k and x['extra']==extra)
 return {tuple(sorted({j if j!=37 else 10 for j in (a,b) if j!=36})) for a,b in r['terms']}
def phase(b,T):
 return [f'PUSH_CONDITION if {b}']+[('NEG' if not m else 'Z q%d'%m if len(m)==1 else 'CZ q%d q%d'%m)for m in sorted(T)]+['POP_CONDITION']
def output(T,dest):
 parts,rem=factor(T)
 print('parts',parts,rem,file=sys.stderr)
 out=[]
 for a,b in parts:
  u=next(i for i in a if i not in b);v=next(i for i in b if i not in a)
  pre=[f'CX q{i} q{u}'for i in a if i!=u]+[f'CX q{i} q{v}'for i in b if i!=v]
  out+=pre+[f'CCX q{u} q{v} q{dest}']+pre[::-1]
 out+=[f'CX q{m[0]} q{dest}' if m else f'X q{dest}'for m in rem]
 return out
out=s[17345:17389]+sum((phase(k,P(17389,k))for k in ('b87','b88','b77','b76')),[])
out+=s[17389:17390]+phase('b1987',P(17418,'q14'))
out+=['SWAP q8 q10']+s[17429:17526]+['CX q12 q5','CCX q5 q33 q7','CX q12 q5','CX q5 q7','CX q33 q7','Z q7 if b66']
out+=output(P(17535,'q10',['q8']),8)
out+=['SWAP q8 q10','CX q10 q33']+s[17418:17429]
assert open('patch.ops').read()=='\n'.join(out)+'\n'
A=sym.State();A.apply(s[:17270]);B=A.fork()
A.apply(s[17270:17535],True);B.q[33]=sym.add(B.q[33],B.q[10]);B.q[10]={}
B.apply(out,True)
print([j for j in range(36)if A.q[j]!=B.q[j]],A.sign.keys()^B.sign.keys(),[k for k in A.bits if A.bits[k]!=B.bits[k]],file=sys.stderr)
assert A.q==B.q and A.sign==B.sign and A.bits==B.bits
print(json.dumps(dict(inputs=sym.N,span=[17270,17535],status='PASS',restore=4)))
