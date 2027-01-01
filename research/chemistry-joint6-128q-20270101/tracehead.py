from shape import *
def trace(k,src='new'):
 lines,g,cut,e=run(src,k,-1)
 w=np.load(src+'/submission.npz')['angle_words'].astype('uint8')
 tab=stream(w);both=np.vstack((tab[:,k],tab[:,k+1]))
 q=[vec(bitmap((np.arange(N)>>i)&1)) for i in range(11)]+[bitmap((both[:,j//7]>>(j%7))&1) for j in range(35)]+[0]*82
 syms=[1<<i for i in range(46)]+[0]*82
 A=[];data=q[:46]+[M]
 for l,line in enumerate(lines[:g[0][0]]):
  op,*ar=line.split()
  if op not in ['CCX','HMR','CX','X']:continue
  a=[int(x[1:]) for x in ar]
  i=a[0]
  if op=='CCX':
   _,j,t=a;A.append((l,a,q[i],q[j],syms[i],syms[j]))
   syms[t]^=1<<len(data)
   data.append(q[i]&q[j]);q[t]^=data[-1]
  if op=='CX':q[a[1]]^=q[i];syms[a[1]]^=syms[i]
  if op=='X':q[i]^=M;syms[i]^=1<<46
  if op=='HMR':raise ValueError
 return A,data,syms
def hd(x):
 return sum(((x>>(i*16))&1)<<i for i in range(77))
