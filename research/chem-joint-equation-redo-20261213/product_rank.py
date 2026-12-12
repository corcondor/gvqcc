exec(open('joint.py').read().split('# Physics:')[0])
# All available terminal products in each bank, modulo affine address functions.
for k in range(15):
 E={};dep=[]
 for j in range(12):
  f=F if j==0 else bit((ar>>(j-1))&1);basis_add(E,f,1<<j)
 for j,(bk,i,v,f,c) in enumerate(deletes):
  if bk!=k:continue
  m=basis_add(E,f,1<<(j+12))
  if m is not None:dep.append(list(inds(m)))
 print(k,'rank',len(E)-12,'dependent',len(dep),'first',dep[:3],flush=True)
