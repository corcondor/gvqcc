from chi63_replay import *
import inspect,json
L=read('child599.kmb')
obs={}
def hook(k,g,w,Q,B,u,st):
 if k in (15723,16059):obs[k]=(Q[:],B[:],u,not st)
V=globals().copy();V['hook']=hook
src=inspect.getsource(replace).replace("if g=='PUSH_CONDITION':","hook(k,g,words,Q,B,use,stack)\n        if g=='PUSH_CONDITION':")
exec(src,V);V['replace'](L[:16059],[{0:plane(i)}for i in range(22)]+[{}for _ in range(14)],[{}for _ in range(6112)],30000)
out={}
for k,(Q,B,u,st) in obs.items():
 a,b,t=[int(z[1:])for z in L[k-1].split()[1:4]]
 U=mul(u,mul(B[2124],mul(Q[a],Q[b])))
 T=mul(U,Q[t]);v=[(i,mul(U,w))for i,w in enumerate(Q+[one])if i!=t]
 js=sorted(set(T)|{j for i,w in v for j in w});idx={j:i for i,j in enumerate(js)}
 pack=lambda a:sum(b<<(idx[j]*N)for j,b in a.items())
 A,J,_=cols([(i,pack(w)) for i,w in v])
 d,h=solve(pack(T),A)
 cl=[i for k,i in enumerate(J) if h>>k&1] if not d else None
 out[k]=cl
 print(k,L[k-1],st,'care',[(j.bit_count(),b.bit_count())for j,b in U.items()],'rank',len(A),'cleaning affine',cl,'leftover',d.bit_count(),flush=True)
Path('mio599_b2124_dirty_clean.json').write_text(json.dumps(out))

