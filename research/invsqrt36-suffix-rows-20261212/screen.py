"""Cut screening and backward use of paid nonlinear directions. See NOTICE."""
from proto import *
from inv_guard import audit,NativeKMB
import json
tape=raw[23:]; b,g,*_=audit(NativeKMB.read('path36.kmb'))
def rank(B):return len(mat(B)[0])
def costs(lo,hi):
 return [sum(b.prob(g[i]) for i in range(lo,hi) if tape[i].startswith(op+' ')) for op in ('CCX','CCZ','CSWAP')]
def trace(lo,hi,flag=False):
 # Propagate each independent product symbol forward, then solve the
 # transposed demand problem using the actual output rows.
 p=[];q=[0]*36;meas={};signed={};pa=[]
 for i in range(lo,hi):
  gate,w,j,c=op(tape[i])
  if b.prob(g[i])!=1:continue
  if gate in ['CCX','CSWAP']:
   k=1<<len(p);p.append(i);pa.append(w)
   q[w[-1]]^=k
   if gate=='CSWAP':q[w[-2]]^=k
  if gate=='CX':q[w[1]]^=q[w[0]]
  if gate=='SWAP':q[w[0]],q[w[1]]=q[w[1]],q[w[0]]
  if gate=='HMR':meas[j]=q[w[0]];q[w[0]]=0
 D=mat(q)[0]
 out={'products':p,'data':{i:vec(k)for i,k in enumerate(q) if k},'dimension':len(D)}
 for i in range(len(p)):
  group='individual' if solve(D,1<<i)!=None else 'combined' if any(v>>i&1 for v in q) else 'internal'
  out.setdefault(group,[]).append(i)
 out['hmr_before_clear']={j:vec(x)for j,x in meas.items()if x}
 out['nonconstant_paid']={i:b.prob(g[i])for i in range(lo,hi)if 0<b.prob(g[i])<1 and tape[i].startswith('CC')}
 return out
def main():
 windows=[(18519,18637),(19006,19258),(19123,19417),(19258,19596),(19417,19812),(19417,20063),(19596,20063),(19596,20116),(19596,20238),(19812,20238),(20063,20376),(21338,21505)]
 swaps=[(639,716),(7431,7437),(8298,8314),(21637,21649),(21649,21683),(21683,21716),(21716,21781),(21781,21835),(21637,21835)]
 cuts=capture(8192,sorted(set(k for w in windows+swaps for k in w)))
 rows=[]
 for i,j in windows+swaps:
  x,y=cuts[i],cuts[j]
  a=rank(x);c=rank(y);r=rank(x+y)-a;u=rank(quad(x)+y)-rank(quad(x))
  d=max(r,u+int(u>0))
  paid=costs(i,j)
  print(i,j,'paid',sum(paid),'data_rank',r,'D2_excess',u,'data_lb',d,'wire_lb',max(a,c)-1)
  row=dict(start=i,end=j,paid=paid,rank=r,excess=u,data_lb=d,wire_lb=max(a,c)-1)
  if (i,j) in [(19596,20116),(21338,21505)]:row.update(trace(i,j));print('classes',[(k,row.get(k))for k in ('individual','combined','internal')])
  rows.append(row)
 Path(__import__('os').environ.get('CUTS_JSON','cuts.json')).write_text(json.dumps(rows,indent=2)+'\n')
 # For b1403 allow an arbitrary affine K' on the surviving wires; only
 # enforce equality with the old donor on the support of the other 3 controls.
 Q=capture(N,[16068])[16068];w=Q[36]
 controls=[w^Q[k] if k!=26 else Q[k]for k in [6,5,10,26,24]]
 f=reduce(and_,controls);assert f==Q[23]
 q=Q[:23]+Q[24:]
 count=0
 for ab in combinations(range(5),2):
  z=reduce(and_,[controls[i]for i in range(5) if i not in ab])
  m=mat([v&z for v in q])[0]
  count+=int(solve(m,f)!=None)
  print('b1403',ab,z.bit_count(),f.bit_count(),len(m),len(m)+int(solve(m,f)==None))
 print('affine matches',count)
if __name__=='__main__':main()
