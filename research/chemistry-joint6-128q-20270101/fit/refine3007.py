from solve import *
x=x0.copy()
best=0
for k in range(16):
 old=best
 for reg in [.0011,.0004,.01,.05]:
  for y,gain in attempt(x,reg=reg,first=48,correct=52,rounds=2,shift=.0009,ridge=.00015,open_tol=1.0004 if k%3==0 else np.inf):
   if gain>best:
    best=gain;x=y
  if best>old:break
 if best==old:break
 save(x,'best')
 print('accepted',k,best,flush=True)
