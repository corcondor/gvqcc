from kq717 import *
from kq718 import ev
W=[1,14,15,18,34,16,35,26]
def block():
 qq=info();obs=qq[4554][:];obs.remove(23)
 ops,e,sol,cons=rev(3921,4554,qq[3921],obs,[1<<5]);assert not e and None not in sol
 return obs,ops,sol
def func(v):return reduce(int.__xor__,v,0)
def norm(x):return x^(4095 if x&1 else 0)
def get():
 z=sigs();src=next(iter(z[(0,1<<24)]))
 filtered=sorted([(d,t)for (ty,d),v in z.items()if ty==1 for t in v if all(src[k]==t[k] for k in W)])
 return src,filtered
if __name__=='__main__':
 src,filtered=get()
 obs,ops,sol=block();print('obs',obs,'viable',len(filtered))
 print('fixed',[(k,axes(sol[k])) for k in W])
 for i,(l,x,y,w)in enumerate(ops):
    if w is not None:print('stage',i,'dep',l,axes(x),axes(y),axes(w))
 print('R uses',[(i,g,p)for i,g,p in ev if 30 in p])
 for i,g,p,h,q,b in replay(xx,0,4554):
    if i in [1352,2807,3921,4554]:print(i,[(j,hex(norm(q[j])))for j in W])

