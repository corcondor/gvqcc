from btransfer import *
import subprocess,sys,os,pickle
def setup(k,pre=19):
 p=transfer(k);p.hi=hi=[0,*range(5,12),*range(23,67)];p.HH=H=[rx(p.G[i],0)for i in hi]
 p.pi=orth(H,77)
 L=[i for i,v in enumerate(p.loss)if v];p.i0=[i for i,v in enumerate(p.loss)if not v]
 s=p.S;g=p.g
 p.U=U=[i for i in range(p.h,len(p.M))if i!=p.t0]
 p.W=W=bs(span([s[i] for i in U]))
 Q=orth([s[i] for i in U],30)
 n=[v<<pre for v in null([sum(dot(s[i-17],q)<<j for j,q in enumerate(Q)) for i in hi[pre:]])]
 p.n=n;p.L=L;p.pre=pre
 p.pr=pr=[h<<15 for h in n]
 return p
def prep(k,pre):
 p=setup(k,pre);L=p.L;s=p.S;g=p.g
 J=[*range(50,74),*p.U];w=lambda v:express(p.W,v)
 print('labels',k,pre,len(p.n),len(L),len(p.W),flush=True)
 with open(f'f{k}.in','w')as f:
  print(len(p.n),len(L),len(p.U),len(p.W),file=f)
  print(*[w(XX(s[j-17]for j in ids(v)))for v in p.pr],*[w(s[j])for j in J],file=f)
  print(*mat([w(p.loss[y])for y in L],len(p.W)),file=f)
  for j in J:
   for v in p.M[j][4:]:
    print(sum(dot(e,v)<<i for i,e in enumerate(p.pr)),v>>67&((1<<24)-1),sum((apply(g,v)>>y&1)<<i for i,y in enumerate(L)),file=f)
 with open(f'gen{k}.in','w')as f:
  print(pre,2000000,file=f)
  for x in p.HH[:pre]:print(*[sum(dot(x&y,z)<<i for i,z in enumerate(p.pi))for y in p.HH[:pre]],file=f)
 Path(f'pre{k}').write_text(str(pre))
def read(k):
 p=setup(k,int(Path(f'pre{k}').read_text()))
 p.labels=defaultdict(list)
 for line in open(f'f{k}.out'):
  j,v=map(int,line.split());p.labels[p.L[j]].append(apply(p.n,v))
 p.gens=[]
 B=bs(p.HH)
 for line in open(f'gen{k}.out'):
  a,b=map(int,line.split());u=apply(p.HH,a);v=apply(p.HH,b);h=u&v
  j=express(B,h)
  if j>>p.pre:p.gens.append((a,b,j))
 print('info',k,len(p.gens),len(p.i0),len(p.L),Counter(map(len,p.labels.values())),len(p.labels),flush=True)
 return p
if __name__=='__main__':
 k,pre=map(int,sys.argv[1:])
 if pre:prep(k,pre)
 else:read(k)
