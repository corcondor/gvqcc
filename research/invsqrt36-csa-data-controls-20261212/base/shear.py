"""Cross-column injective linear shifts, with known nonlinearity masks.
Coordinates per class are compressed after allowing arbitrary class constants.
"""
from bridge import *
def ordinary(lane,k):
 q,D=table(lanes[k+lane])
 if k==4:
  w=[json.loads(l[l.index('{'):])for l in open('testC.log')if '[51,771,'in l][lane]
  return w['edges'],w['words']
 else:
  t=lanes[k+lane]
  return [[q.index(int(x[1:])) for x in s[j].split()[2:]]for j in t],choices(enum(t),[51,771])
def model(lane,mode):
 groups=[2]+mode
 data=[table(lanes[k+lane])[1]for k in groups]
 series=[[] for i in range(2*len(data))]
 for i in range(11):
  vals=[list(xx[i][0])for xx in data]+[list(xx[i][1])for xx in data]
  M=basis(trim([classes[i]]+sum(vals,[])))[0]
  assert len(M)<=11
  for v,r in zip(vals,series):r.append([((solve(M,z)>>1)<<(i*10))for z in v])
 F=[[sum(t)for t in zip(*o)]for o in series]
 x,y=F[0],F[len(data)]
 bits=[1023<<(i*10)for i in range(11)]
 K=[];sets=[]
 for i,k in enumerate(mode,1):
  T,w=ordinary(lane,k)
  states,G=shifts(F[i],T,w,bits)
  assert states[-1]==F[i+len(data)]
  K+=states[0]+G;sets.append(states)
 return x,y,trim(K),sets,bits
def run(lane,mode):
 x,y,K,sets,bits=model(lane,mode)
 print('lane',lane,mode,'borrowed space',len(K),flush=True)
 cnt=Counter();first=None;record=set()
 for w,T,p in candidates(lane):
  R,J=shifts(x,T,w,bits);r=[R[-1][i]^j for i,j in zip(p,y)]
  # one S_3 permutation for each independent B sample. Quotient by relabeling the three axes 
  N=mask(bits,w)
  if len(N)<3:continue
  cnt['tuples']+=1
  # three allowed target directions propagated to output
  def shiftat(i,g):
   a=[0]*3;t,v=T[i];a[t]=a[v]=g
   for (b,d),m in zip(T[i+1:],N[i+1:]):
    t=(a[b]^a[d])&m;a[b]^=t;a[d]^=t
   return a[p[0]]^(a[p[1]]<<110)
  goal=r[0]^(r[1]<<110)
  # independent arbitrary affine shifts added to B selector data before each gate
  Z=K+[a<<110 for a in K]+[shiftat(i,u&v)for i,v in enumerate(N)for u in K]
  sol=solve(basis(Z)[0],goal)
  if sol is None:continue
  cnt['relaxed']+=1
  if first is None:first=w,T,p,inds(sol)
  # Borrow only live directions, preserving execution order. C / A all-pre or all-post cases first.
  for sam in product(*[[t[0],t[-1]]for t in sets]):
   L=trim(sum(sam,[]))
   Y=L+[a<<110 for a in L]+[shiftat(i,u&v)for i,v in enumerate(N)for u in L]
   ok=solve(basis(Y)[0],goal)
   if ok!=None:
    cnt['simple']+=1;print('SIMPLE',lane,mode,w,T,p,inds(ok));return
 print(cnt,first,flush=True)
if __name__=='__main__':
 for mode in [[4],[0],[0,4]]:
  for lane in [0,1]:run(lane,mode)
