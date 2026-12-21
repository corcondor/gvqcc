from labelsb import *
def prep2(k,pre=20):
 p=setup(k,pre);s=p.S;g=p.g
 J=[*range(50,74),*p.U];t=p.t=[x for x,n in Counter(p.loss).most_common() if x and n>1][:2];assert rank(t)==2
 W=bs(t+span([s[j]for j in p.U]))
 B=bs(span(t+span([s[j]for j in p.U])));assert len(B)==len(p.W)
 w=lambda v:express(B,v)>>2
 p.W=B;p.I=[y for y in range(76)if w(p.loss[y])]
 p.K=[y for y in range(76)if not w(p.loss[y])]
 assert len(p.I)==24
 p.parts=[p.I+[y for y in p.K[:38]],p.K[38:]]
 return p,J,w
def inputs(k,pre=20):
 p,J,w=prep2(k,pre);s=p.S;g=p.g
 for part,L in enumerate(p.parts):
  with open(f'd{k}_{part}.in','w')as f:
   print(len(p.n),len(L),len(p.U),len(p.W)-2,file=f)
   print(*[w(XX(s[j-17]for j in ids(v)))for v in p.pr],*[w(s[j])for j in J],file=f)
   print(*mat([w(p.loss[y])for y in L],len(p.W)-2),file=f)
   for j in J:
    for v in p.M[j][4:]:
     print(sum(dot(e,v)<<i for i,e in enumerate(p.pr)),v>>67&((1<<24)-1),sum((apply(g,v)>>y&1)<<i for i,y in enumerate(L)),file=f)
 print(k,'T',p.t,'I',p.I,flush=True)
def read2(k,pre=20):
 p,J,w=prep2(k,pre);p.labels=defaultdict(list)
 for part,L in enumerate(p.parts):
  for line in open(f'd{k}_{part}.out'):
   j,v=map(int,line.split())
   if v:p.labels[L[j]].append(apply(p.n,v))
 B=bs(p.HH);p.gens=[];seen=set()
 for line in open(f'gen{k}.out'):
  a,b=map(int,line.split());u=apply(p.HH,a);v=apply(p.HH,b);h=u&v
  j=express(B,h)
  if (j>>p.pre) not in seen and (j>>p.pre):p.gens.append((a,b,j));seen.add(j>>p.pre)
 print('read',k,len(p.gens),len(p.labels),sum(map(len,p.labels.values())),flush=True)
 return p
if __name__=='__main__':
 k=int(sys.argv[1]);inputs(k)
