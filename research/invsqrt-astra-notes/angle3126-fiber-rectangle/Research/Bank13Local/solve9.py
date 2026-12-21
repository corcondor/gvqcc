from shift import *
def raw(sf,name=''):
 fi=open(here/(sf.file()+name+'.out'))
 gam=[];Z=[]
 for s in fi:
  i,t=map(int,s.split())
  if i<0:break
  gam.append(t);Z.append(defaultdict(list))
 for s in fi:
  i,y,z=map(int,s.split());Z[i][y].append(z)
 return gam,Z
def bucket(W,d,r,P):
 w=repeat(P,r)
 A=bs([v&w for v in W])
 b,h=red(A,d&w)
 return h if not b else None,len(A)
