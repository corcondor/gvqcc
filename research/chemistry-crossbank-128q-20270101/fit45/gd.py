from solve import *
x=load('start.npz')
best=(f0-evalall(x)[0])*scale
for it in range(30):
 free[:,:127]=abs(x[:,:127])>1.e-7
 before=best
 for j in range(15):
  g=model(x);G=full.F
  y=pcg(lambda v:G.lin(v)+2.*v,coupled(.001,.0002,8.),-g,35)
  v=y.reshape(x.shape)
  bad=(x*(x+v*.03)<0);bad[:,127]=0
  if bad.any():free[bad]=False;continue
  break
 print('norm',norm(g),norm(v),int(free.sum()),flush=True)
 for rate in [.3,.1,.03,.01,.003,.001,.0002]:
  if (x[:,:127]*(x[:,:127]+v[:,:127]*rate)<0).any():continue
  b=transition(x,v*rate)
  a,gain,info,_,c,ok=retract(b,nt=10)
  print(rate,gain,ok,flush=True)
  if ok and gain>best:
   best=gain;x=a;save(x,'gd')
   print('accepted',it,gain,flush=True);break
 if best==before:break
