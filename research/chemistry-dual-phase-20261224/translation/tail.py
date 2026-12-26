from build import *
D=json.load(open(S/f'{k}.json'))
G=D['gates']
s,P,pt,pool=pools(D['dual_line'])
unique=[]
for u,v in itertools.combinations(U,2):
 if v>u^v and u^v in U:continue
 ker=orth(pt[u]+pt[v],30)
 for m in range(1,1<<len(ker)):unique.append((u,v,apply(ker,m)))
B=bs([tensor(p,t)for u,v,t in G for p in [u,v]])
uv=[]
for g in unique:
 u,v,t=g
 w,r=red(B,tensor(u,t));z,s=red(B,tensor(v,t))
 assert w==z==0
 if (r>>180) and (s>>180) and (r^s)>>180:uv.append([g,r,s])
print(k,len(uv),len(set((r>>180,s>>180)for _,r,s in uv)),flush=True)
Y=[red(B,w)[1]for w in diffs]
fc=[sum((y>>j&1)<<i for i,y in enumerate(Y))for j in range(188)]
def dot(a,b):return (a&b&d).bit_count()&1
def low():return XX(G[i][2] for i in range(90)if dot(fc[2*i],fc[2*i+1]))
R=low()^XX(rows[i][0]for i in ids(d))
Z=fc[180:]
def linear(v):
 assert not (v&sum(1<<(2*i+1)for i in range(90)))
 return [XX(G[i][2] for i in range(90)if (v>>(2*i))&1 and dot(w,fc[2*i+1])) for w in Z]
def proj():return [sum(dot(a,b)<<i for i,b in enumerate(Z)) for a in Z]
with open(S/f'{k}.in8','w')as f:
 print(len(uv),R,*proj(),file=f)
 for (u,v,t),x,y in uv:print(x>>180,y>>180,t,*linear(x),*linear(y),file=f)
