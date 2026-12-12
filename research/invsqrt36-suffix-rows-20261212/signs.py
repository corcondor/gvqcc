from coordinates import *
import subprocess
from itertools import combinations
def filter(B,t,program='./factor'):
 assert B[0]==W
 m=mat(quad(B))[0]
 U=B[1:];n=len(U)
 D={}
 def encode(x):
  y=rem(m,x);add(D,y,1<<len(D));return solve(D,y)
 z=[encode(x&y&w) for x,y,w in combinations(U,3)]
 c=solve(D,rem(m,t))
 print('factor',len(U),'rank',len(m),len(D),'ok',c!=None,flush=True)
 if c==None:return
 if c==0:return 'free'
 d=len(D);assert d<=512
 enc=f'{n} {d}\n'+'\n'.join(' '.join(str(x>>j&0xffffffffffffffff) for j in range(0,d,64)) for x in [c]+z)+'\n'
 out=subprocess.run([program],input=enc,text=True,capture_output=True,check=True).stdout;print(out,flush=True)
 if 'found' not in out:return
 abc=list(map(int,out.split('found')[1].split()))
 u,v,w=[xorlist(U,vec(m0))for m0 in abc]
 assert solve(m,t^(u&v&w))!=None
 return abc
def factors(B,t):
 import os
 m=mat(quad(B))[0];U=B[1:];D={}
 def encode(x):
  y=rem(m,x);add(D,y,1<<len(D));return solve(D,y)
 z=[encode(x&y&w) for x,y,w in combinations(U,3)]
 c=solve(D,rem(m,t));d=len(D);n=len(U)
 assert c and 0<d<=512
 enc=f'{n} {d}\n'+'\n'.join(' '.join(str(x>>j&0xffffffffffffffff) for j in range(0,d,64)) for x in [c]+z)+'\n'
 out=subprocess.run([sys.argv[1]],input=enc,text=True,capture_output=True,check=True,env=dict(os.environ,DUMP_FACTORS='1')).stdout
 return list(map(int,out.splitlines()[1].split()))
def search(b,f,g):
 good=factors(b,g)
 print('factors',len(b),len(good),flush=True)
 m=mat(quad(b))[0];k=mat(quad(b+[g]))[0]
 x=rem(m,g);y=rem(k,f)
 assert x and y
 # Each possible temporary product can be written with two linear factors
 # that both pass the cubic feasibility filter for g.
 for a,v in combinations(good,2):
  if a^v<v:continue
  w=xorlist(b[1:],vec(a))&xorlist(b[1:],vec(v))
  if solve(mat([rem(m,w&u)for u in b])[0],x)==None:continue
  if solve(mat([rem(k,w&u)for u in b+[g]])[0],y)!=None:
   print('shared',a,v,flush=True);return a,v
if __name__=='__main__':
 b=ms+[Y0,Y1]
 assert search(b,A[24],A[9])==(3,24)
 assert filter(b,A[9],sys.argv[1])==[3,24,4065]
 a,b,c=filter(co,Y0,sys.argv[1])
 assert (a,b,c^a)==(3,72,774) # equivalent modulo the quadratic product a*b
