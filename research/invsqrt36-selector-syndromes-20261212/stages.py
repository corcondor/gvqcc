from routes import *
from unique import trace
class Point:
 def __init__(self,i,ops): 
  self.i=i;self.ops=ops; self.U=trace(ops)
  self.Z=[self.U[k]for k in TAGS]; self.S=Y0+self.Z
  assert len(trim(self.S))==len(trim(self.U))==len(trim(self.S+self.U))==22
 def data(self,coins):
  U=closure(Y0,self.S);spaces=[U];targets=[]
  for d,ix in coins:
   v=combine(self.U,ix)
   assert deg(U,v)==d+2
   targets.append(v);U=closure(U+[v],self.S)
   spaces.append(U)
  assert len(U)==22
  return targets,spaces
def traces():
 import sibling as R
 import contextlib,io,ast
 out={}
 for i in A+['x'+str(j)for j in M]:
  k=Point(i,P[i] if type(i)==int else Mixed[int(i[1:])])
  for j in [14,16,18]:R.B[j]=k.U[j]
  outt=io.StringIO()
  with contextlib.redirect_stdout(outt):b=R.solve(TAGS,1.75 if i in A else 2)
  path=ast.literal_eval(outt.getvalue().split('path ')[1])
  coins=[(d,list(map(int,y[0].split('+'))))for d,w,y in path]
  v,s=k.data(coins)
  print(i,b,coins,[len(w)for w in s],flush=True)
  out[i]=coins
 Path('orders.json').write_text(json.dumps(out))
def iterate():
 for key,coins in read('orders').items():
  i=int(key) if key.isdigit() else key
  k=Point(i,P[i] if type(i)==int else Mixed[int(i[1:])])
  yield k,coins,*k.data(coins)
if __name__=='__main__':traces()
