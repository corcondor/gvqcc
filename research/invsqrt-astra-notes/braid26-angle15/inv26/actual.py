from functools import reduce
from carry import *
H={2205+12*i:1 for i in range(13)}
S=sim(H,set(sites),Ns=8192)
M=S[sites[0]][0][36]
V=[[S[j][0][int(k[1:])]for k in d[j].split()[1:4]]for j in sites]
print('ranks',len(base(sum(V,[])+[M])))
for j in range(12):
 x,y=sites[j:j+2]
 vv=[reduce(int.__xor__,[V[j][i]for i in ix(u)],0)for u in range(1,8)]
 Q=S[y][0];print(j,[(l+1,ix(solve(base(Q),v)[1]))for l,v in enumerate(vv)if not solve(base(Q),v)[0]],'joint',len(base(V[j]+V[j+1]+[M])))
