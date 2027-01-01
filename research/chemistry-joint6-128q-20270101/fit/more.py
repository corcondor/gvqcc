from solve import *
x=load('best.npz')
best=(f0-evalall(x)[0])*scale
print('start',best)
for k in range(12):
 old=best
 for tol,reg in [(np.inf,.0011),(np.inf,.01),(1.001,.15),(1.0001,1.),(np.inf,.0005)]:
  for y,gain in attempt(x,reg=reg,first=52,correct=58,rounds=2,shift=.0009,ridge=.00015,open_tol=tol):
   if gain>best:
    best=gain;x=y
  if best>old:break
 if best==old:break
 save(x,'more')
 print('accepted',k,best,flush=True)
