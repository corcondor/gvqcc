import json,z3,sys
D=json.load(open('loan_table.json'))['table']
def repack(i,k):return sum((i>>j&1)<<p for p,j in enumerate(x for x in range(8) if x!=k))
k=int(sys.argv[1]); secs=int(sys.argv[2])
p=[]; y=[]; u=[]
for x in sorted(map(int,D)):
 a=repack(x,k); sel=x>>k&1
 p.append(a);y.append(D[str(x)]);u.append(sel)
N=len(p)
S=z3.SolverFor('QF_BV'); S.set(timeout=1000*secs,random_seed=k+19)
def vec(bits):return z3.BitVecVal(sum(b<<j for j,b in enumerate(bits)),N)
ones=vec([1]*N); zero=vec([0]*N); gateList=[ones]+[vec([x>>i&1 for x in p]) for i in range(7)]
names=[]
def g(name,vals):
 ws=[z3.Bool(f'{name}_{i}') for i in range(len(vals))];names.append(ws)
 out=zero
 for n,m in zip(ws,vals):out=out^z3.If(n,m,zero)
 return ws,out
def pack(w):return z3.Concat(*[z3.If(x,z3.BitVecVal(1,1),z3.BitVecVal(0,1)) for x in reversed(w)])
for i in range(8):
 a,A=g(f'a{i}',gateList); b,B=g(f'b{i}',gateList)
 # first linear factor is normalized to omit constant; each gate's affine terms can be absorbed by later linear combinations
 S.add(z3.Not(a[0]),z3.Not(b[0]),z3.ULT(pack(a),pack(b)),pack(a)!=z3.BitVecVal(0,len(a)))
 gateList.append(A&B)
_,delta=g('d',gateList[:8+5]);_,base=g('h',gateList)
S.add((base^(delta&vec(u)))==vec(y))
r=S.check()
print(k,r,flush=True)
if r==z3.sat:
 m=S.model(); coefficients=[sum(z3.is_true(m.eval(v,model_completion=True))<<i for i,v in enumerate(w)) for w in names]
 print(coefficients,flush=True)
 json.dump(dict(selector=k,masks=coefficients),open(f'xag{k}.json','w'))
