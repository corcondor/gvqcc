from twin import *
import sys
def check(k,source,save):
 d=Hi(k);b=Second(k)
 Q=choose(d,'g');R=choose(b,'b')
 I=pickle.load(open(f'initial{k}.pkl','rb'))
 W=np.array([x[3] for x in I],dtype=np.uint64)
 T={}
 def mark(v):
  if v not in T:T[v]=int.from_bytes(np.packbits((np.bitwise_count(v&W)&1)^1,bitorder='little'),'little')
  return T[v]
 stats=Counter();sol=[];best=0
 for row in open(source):
  if not row.endswith("\n"):continue
  a,ahi,c,chi=map(int,row.split());ga=a^(ahi<<64);gb=c^(chi<<64);w=ga&gb
  ac,bc,wc=[express(d.B,v)for v in [ga,gb,w]]
  A=[]
  for src,g in [(Q,ga),(R,gb)]:
   for y in ids(g&C):
    z=[v for v in src[y]if not dot(v,ac) and not dot(v,bc) and dot(v,wc)]
    if not z:break
    A.append(z)
   if not z:break
  if not z:stats['fail']+=1;continue
  def step(Q,chain):
   nonlocal best
   stats[len(chain)]+=1
   if len(chain)>best:best=len(chain);print('best',len(chain),ga,gb,chain,flush=True)
   if len(chain)>=1:sol.append((ga,gb,chain,Q))
   if len(chain)>=5:return
   sq=(1<<len(I))-1
   for Z in sorted(Q,key=len):
    p=0
    for v in Z:p|=mark(v)
    sq&=p
    if not sq:return
   for j in ids(sq):
    if chain and j<=chain[-1]:continue
    if rank([I[i][3]>>20 for i in chain+[j]])!=len(chain)+1:continue
    V=[[v for v in Z if not dot(v,I[j][3])] for Z in Q]
    step(V,chain+[j])
  step(A,[])
 print(stats,'saved',len(sol))
 pickle.dump(sol,open(save,'wb'))
if __name__=='__main__':check(int(sys.argv[1]),sys.argv[2],sys.argv[3])
