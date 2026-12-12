from screen import *
def translated():
 # Times at which each carry is observed, before the indicated operation.
 watch={19609:14,19627:7,19632:30,19638:15,19715:14,19720:7,19726:30,19736:14,19742:7,19750:14,19756:2,19851:23,19864:15,19870:30,19946:15,19951:7,19957:14,19967:15,19973:7,19981:15,19987:11,20088:8}
 names='L K V U a0 a1 a2 a3 a4 a5 a6 Y W S b0 b1 b2 b3 b4 b5 b6 T'.split()
 q=[0]*36;ids=[];ps=[];sig=[];hd=[];adders=[]
 for i in range(19596,20116):
  if i in watch:
   t=q[watch[i]]
   if i==19987:t^=0 # q11 was affine at entry
   ids.append(t)
  gate,w,j,c=op(tape[i])
  if gate=='Z' and c!=None and c<110:sig.append((c,q[w[0]]))
  if b.prob(g[i])!=1:continue
  if gate=='CCX':q[w[-1]]^=1<<len(ps);ps.append(i)
  if gate=='CX':q[w[1]]^=q[w[0]]
  if gate=='SWAP':q[w[0]],q[w[1]]=q[w[1]],q[w[0]]
  if gate=='HMR':hd.append((j,q[w[0]]));q[w[0]]=0
 M=mat(ids)[0]
 assert len(M)==len(names)==len(ps)
 def decode(v):return solve(M,v)
 def display(v):return '+'.join(names[i]for i in vec(v)) or '0'
 q=list(map(decode,q))
 out=mat(q)[0];print('Independent formal product directions demanded by exit:',len(out))
 for i,z in enumerate(q):
  if z:print('q'+str(i),display(z))
 print('single',[n for i,n in enumerate(names) if solve(out,1<<i)!=None])
 print('mixed',[n for i,n in enumerate(names) if solve(out,1<<i)==None and any(z>>i&1 for z in q)])
 print('internal',[n for i,n in enumerate(names) if all(not z>>i&1 for z in q)])
 print('Incoming signs (up to entry affine terms):',[(i,display(decode(v)))for i,v in sig])
 print('Measurement columns in parent:',[(i,display(decode(v)))for i,v in hd])
if __name__=='__main__':translated()
