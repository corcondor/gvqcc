from emit import *
def apply_markers(pg,s,V,groups):
 for j,(w,sol) in enumerate(groups):
  if w: pg.selector(s.c,w,f'x{s.c}_{j}')
 for t,i in enumerate(s.keep):
  u,v=s.uv[t];a=apply(V,u);b=apply(V,v)
  for w,sol in groups:
   if sol>>(2*t)&1:a^=mixmask(s.c,w)
   if sol>>(2*t+1)&1:b^=mixmask(s.c,w)
  pg.pay(a,b,s.S[i],'tail'+str(i))
 pg.finish()
 return pg
