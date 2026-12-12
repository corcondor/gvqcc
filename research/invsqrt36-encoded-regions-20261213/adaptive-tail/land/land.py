"""Rank check on the two late controlled corrections. Original builder Syed Asad Ali.
Usage: python land.py PATH_TO_EARLY_DIRECTORY"""
import numpy as np,itertools,sys,kickmix,json,hashlib
from pathlib import Path
folder=Path(sys.argv[1])
sys.path.insert(0,str(folder/'base'))
import sym
file=folder/'early36.kmb'
sha=hashlib.sha256(file.read_bytes()).hexdigest()
assert sha=='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
s=str(kickmix.Circuit.from_file(str(file))).splitlines()[23:]
st=sym.State()
def vals(q):
 assert all(not k for k in q)
 return np.unpackbits(np.frombuffer(q.get(frozenset(),0).to_bytes((sym.N+7)//8,'little'),'u1'),bitorder='little')[:sym.N]
def packed(W):
 out=np.zeros(sym.N,'i4')
 for k,i in enumerate(W):out|=vals(st.q[i]).astype('i4')<<k
 return out
def rank(A):
 B={}
 for j in A:
  while j and j.bit_length() in B:j^=B[j.bit_length()]
  if j:B[j.bit_length()]=j
 return len(B)
def branch(x,y,width,S):
 M=[]
 R=[]
 for j in range(11):
  z=np.unique((x[S==j]<<width)|y[S==j])
  T={int(v>>width):int(v&((1<<width)-1))for v in z}
  assert len(T)==len(z)
  M.append(T)
 r={}
 for i,j in itertools.combinations(range(11),2):
  u,v=M[i],M[j]
  w=[u[x]^v[x] for x in u if x in v]
  r[i,j]=rank([a^w[0]for a in w]) if w else 0
 best=max((sum(r[t] for t in itertools.combinations(g,2))/(n*n//4),g)for n in range(2,12)for g in itertools.combinations(range(11),n))[1]
 a=sum(r[t]for t in itertools.combinations(best,2));b=len(best)**2//4
 return dict(levels=best,sum_ranks=a,max_per_switch=b,minimum=(a+b-1)//b,level_shapes=[len(x) for x in M],ranks=[[r[i,j]for i in range(j)] for j in range(11)])
st.apply(s[:19756]);S=packed([13,17,28,29]);assert sorted(set(S))==list(range(11))
rows=[
 ([4,6,2,10],[],19757,19783,4),([19,5,11,33],[],19757,19784,4),([0,22],[],19784,19810,3),([3,32],[],19810,19834,3),
 ([21,16,26,12],[6,22],19834,19879,7),([18,34,35,20],[5,32],19879,19964,7)]
out=[]
for W,aux,a,b,n in rows:
 X=st.fork()
 st.apply(s[st.clock:a])
 if a>=19834:assert not st.q[15]
 x=packed(W+aux)
 st.apply(s[a:b]);y=packed(W)
 r=branch(x,y,len(W),S)
 assert r['minimum']==n
 out.append(dict(data=W,other=aux,start=a,end=b,parent_paid_for_group=n,**r))
 st=X
st.apply(s[st.clock:19834])
W=[21,16,26,12,18,34,35,20]
x=packed(W+[6,22,5,32])
controls=[13,17,28,29,9,25]
a=packed(controls)
masks=[int(a[np.flatnonzero(S==j)[0]])for j in range(11)]
assert all(np.all(a[S==j]==masks[j]) for j in range(11))
st.apply(s[st.clock:19964]);y=packed(W)
joint=branch(x,y,len(W),S)
pairs=[(0,1),(0,3),(0,4),(0,6),(1,3),(1,4),(3,4)]
num=sum(joint['ranks'][j][i] for i,j in pairs)
den=max(sum(((masks[i]^masks[j])&m).bit_count()%2 for i,j in pairs)for m in range(64))
assert num==54 and den==4
print(json.dumps(dict(parent=sha,N=sym.N,counts=np.bincount(S).tolist(),checks=out,total_minimum_separate=28,joint=joint,masks=masks,dual_pairs=pairs,sum_ranks=num,per_gate=den,min_joint=(num+den-1)//den),indent=2))
