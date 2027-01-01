from shape import *
from hashlib import sha256
from collections import Counter
ROOT=Path(__file__).resolve().parent
def read(name):return json.loads(next((ROOT/'data').glob(name)).read_text())
def getC(k):return read('ordinary%d_*.json'%k)
def edited(w,edits):
 w=w.copy()
 for a,t in edits.items():
  for j in range(5):
   b=(t>>(6*j))&63
   w[int(a),40+j]^=b^((b&32)<<1)
 return w
def delta(w,k):
 u=w[:,5*k:5*k+5]^w[:,5*k-5:5*k]
 assert ((u>>5)==3*(u>>6)).all()
 return [sum((int(y)&63)<<(6*j) for j,y in enumerate(x)) for x in u]
def check(k,Y):
 c=getC(k)
 bad=[]
 for addr,t in enumerate(Y):
  h,l=divmod(addr,16)
  if l not in c['ordinary']:continue
  j=c['ordinary'].index(l)
  y=c['high'][h]^c['low'][j]
  for a,b,u,v,s in c['gates']:
   if ((a>>h)^(v*2>>j))&((b>>h)^(u*2>>j))&1:y^=s
  if y!=t:bad.append(addr)
 return len(bad)
def metrics(w,k,src='new'):
 from angle_audit import bank
 c=km.Circuit.from_file(src+f'/angle_k_{k}.kmb')
 try:bank(c,k,w,False);err='PASS'
 except ValueError as e:err=str(e)
 return err
def grid(w,k):
 l,g,cut,e,W,cs,cols,inv,out,targets,C,V=shape('new',k,-1)
 Y=delta(w,k);X=delta(orig,k)
 changes=[a for a in range(N) if Y[a]!=X[a]]
 c=getC(k)
 H=[x&mask for x in V];T=[(u&v)&mask for _,_,u,v in g]
 y=[sum((((x^z)>>i)&1)<<a for a,(x,z) in enumerate(zip(Y,X))) for i in range(30)]
 return dict(changes=len(changes),ordinary_mismatch=check(k,Y),ordinary_changed=sum(a%16 in c['ordinary'] for a in changes),exceptional_changed=sum(a%16 not in c['ordinary'] for a in changes),residual_rank=len(basis(y)),residual_mod_full=len(basis(H+T+y))-len(basis(H+T)),parent=metrics(w,k))
if __name__=='__main__':
 p=np.load('new/submission.npz')
 orig=p['angle_words'].astype('uint8')
 w8=read('w858*');x=w8['cT6_edits'];z=read('edits*')
 res={}
 for key,w in [('base',orig),('w858',edited(orig,x)),('inst15',edited(orig,z)),('dual',edited(edited(orig,x),z))]:
  live=np.zeros((N,76),bool);live[:,0]=1
  changed=0
  for j,(a,b) in enumerate(p['tree_edges']):
   changed+=int(np.sum((orig[:,j]!=w[:,j])&live[:,a]))
   live[:,b]=live[:,a]&(orig[:,j]%64!=0);live[:,a]&=orig[:,j]%64!=32
  res[key]=dict(table_hash=sha256(w.tobytes()).hexdigest(),live_edits=changed,**{'k%d'%k:grid(w,k) for k in [8,9]})
 print(json.dumps(res,indent=2))
