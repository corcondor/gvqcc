from kq719 import *
from kq721 import chunks
import ast
def recover(found):
 tag=int(found.split()[1])
 u,v=ast.literal_eval('('+found[found.index('['):].replace('] [','],[')+')')
 h=[s for s in Path('r720.log').read_text().splitlines()if s.startswith('hit ')][tag]
 _,n,ty,d,G,guess,cnt=h[:h.index('[')].split();d=int(d);G=int(G)
 Y=ast.literal_eval(h[h.index('['):h.index(']')+1])
 obs,ops,sol=block();src,filtered=get();D,T=filtered[int(ty)]
 assert d==D
 P={i:(G>>(2*j))&3 for j,(i,x,y,z)in enumerate(ops)}
 for j,(k,op,q)in enumerate(chunks()):
    for s,(l,x,y)in enumerate(op):P[l]=(v[j]>>(s*2))&3
 for j,i in enumerate(i for i,g,p in ev if g=='CCX'and 1352<=i<2807):
    P[i]=(u[j//64]>>(2*(j%64)))&3
 OUT={}
 for i,g,p,gg,q,b in replay(xx,0,4554):
    if i==3921:assert [norm(x)for x in q]==Y
    if i==4554:
       assert all(norm(q[k])==T[k]for k in active)
       print('stage valid',ty,d,axes(D),flush=True)
       return OUT,q[:],D
    if i in P:
       a,b,t=p
       pol=P[i];b1=(pol&1)^(q[b]&1);a1=(pol>>1)^(q[a]&1)
       if a1 or b1:OUT[i]=[a1,b1]
       q[t]^= (q[a]&q[b])^((q[a]^(M*a1))&(q[b]^(b1*M)))
 raise Exception("did not finish")

import json
def solveS(start=4554,stop=4623,lim=30000,goal=True,tag='a'):
 s=Model();t0=perf_counter()
 xx=list(range(4,16));M=(1<<len(xx))-1
 good=[k for k in range(36) if k not in [13,17,28,14,15,18]]
 free=[k for k in range(36) if k not in (13,17,28,21)]
 D=[s.v() for k in range(36)]
 T={};u={};rr=0
 for i,g,p,h,q,b in replay(xx,0,6587):
   if i<start or not h and i!=6587:continue
   if i==start: rows=[[1 if y>>j&1 else -1 for y in Y0] for j in range(len(xx))]
   if i==stop:
      T={k:s.v()for k in free}
      for row in rows:
        for k,v in T.items():row[k]=s.xor(row[k],v)
   if i==6413:
      for j,row in enumerate(rows):
        for k in good:s.iff(row[k],D[k]*(-1 if ((q[k]>>j&1)^(k==24)^(j==10 and k in (22,25,29,31))) else 1))
      s.S.add_clause([D[k]for k in good])
   if i==6587:
      for row in rows:s.S.add_clause([row[14]])
      break
   if g=='CCX'and i<stop:
     A,B=s.v(),s.v();u[i]=(A,B)
   for row in rows:
      if g=='X':row[p[0]]*=-1
      if g=='CX':row[p[1]]=s.xor(row[p[1]],row[p[0]])
      if g=='CCX':
        a,b,t=p
        if i<stop:w=s.prod(s.xor(row[a],A),s.xor(row[b],B))
        else:w=s.prod(row[a],row[b])
        row[t]=s.xor(row[t],w)
      if g=='HMR':row[p[0]]=-1
      if g=='SWAP':row[p[0]],row[p[1]]=row[p[1]],row[p[0]]
      if g=='CSWAP':raise ValueError()
 print('setup',start,stop,len(u),s.S.nof_vars(),s.S.nof_clauses(),flush=True)
 from itertools import combinations
 opts=[[j]for j in good];opts+=[[24,j]for j in good if j!=24];opts+=[[5,6,8,9,10,12,23,26,30,33],[22,25,29,31,24],[22,25,29,31],[0,3,6,11,19,20]]
 from kq638 import candidates
 from kq638 import equations
 eq=equations()[-1]
 for z in eq:s.S.add_clause([-reduce(s.xor,[D[j]for j in good if z>>j&1],-1)])

 s.S.conf_budget(lim)
 res=s.S.solve_limited(assumptions=[w if goal>>k&1 else -w for k,w in enumerate(D)])
 print('fullD',start,stop,res,s.S.accum_stats()['conflicts'],round(perf_counter()-t0,2),flush=True)
 if not res:return
 m=s.S.get_model();val=lambda x:int(m[abs(x)-1]==x)
 hit=dict(start=start,stop=stop,D=[k for k in good if val(D[k])],T=[k for k,x in T.items()if val(x)],U={k:[val(v)for v in x]for k,x in u.items()if any(map(val,x))})
 hit['U']={**U0,**hit['U']};Path(f'kq724_{tag}.json').write_text(json.dumps(hit))
 print('solution',hit['D'],hit['T'],len(hit['U']),flush=True)
 return True

if __name__=='__main__':
 found=next(line for line in Path('r722.log').read_text().splitlines() if line.startswith('found '))
 U0,Y0,D0=recover(found)
 solveS(4554,4623,10000,D0,"main")

