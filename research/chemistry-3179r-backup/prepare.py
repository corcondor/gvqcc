from model import *
def bank0():
 a=relations(0)
 tr,H,e,split,hi0,mix,hh,ll,out,b0,lo,hi,X,M,MM,cells,flatv,cmasks,dep,z,S,h,free,freev=a
 for y,r in dep.items():
  z[y]=apply(z,r^(1<<y))
  h[y]=apply(h,r^(1<<y))
 M[:]=[sum(((v>>i)&1)<<j for j,v in enumerate(z))for i in range(190)]
 assert rank(M+hi0)<=149
 return a
def write_job(a,early,num):
 tr,H,e,split,hi0,mix,hh,ll,out,b0,lo,hi,X,M,MM,cells,flatv,cmasks,dep,z,S,h,free,freev=a
 fcols=[i for i in range(144,160)if i not in dep]
 er=[v for j in early for v in M[2*j:2*j+2]]
 start=hi0
 p=87-(rank(start+er+[1<<y for y in fcols])-len(fcols))
 t=[f'160 {len(start)} {len(dep)} {len(er)} 87 {p} {len(fcols)}']
 for v in start+list(dep.values())+er:t.append(' '.join(str((v>>(64*j))%2**64)for j in range(3)))
 t.append(' '.join(map(str,fcols)))
 Path(f'job{num}.in').write_text('\n'.join(t)+'\n')
 Path(f'job{num}.idx').write_text(' '.join(map(str,early)))
 print('job',num,p,87-len(er),fcols)
