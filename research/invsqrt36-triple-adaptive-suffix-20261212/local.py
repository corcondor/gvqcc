"""Complete local suffix, never installed into a benchmark KMB. Original builder Syed Asad Ali."""
from stage import *
def branch(m,i,j,bank,inputs,terms):
 dest=m.pop(i)
 src=[(L[k],m[k]) if k else (one,36) for k in inputs]
 tmp=[];seq=[];cost=0
 def use(k):
  return [src[h][1] for h in inds(k)]
 def val(k):
  return lin([a for a,w in src],k)
 for l,r in terms[:-1]:
  w=bank.pop(0);a=use(l);b=use(r)
  seq+=lt.product(a,b,w)
  src.append((val(l)&val(r),w));tmp.append((a,b,w));cost+=1
 a,b,c=terms[-1]
 seq+=lt.controlled([use(a),use(b),use(c)],'CCZ')
 t=L[i]^(val(a)&val(b)&val(c))
 seq+=lt.correct({w:v for v,w in src[1:]},t)
 for z,(a,b,w) in enumerate(reversed(tmp)):
  h=j+1+z
  def fromw(xs):
   reg={w:v for v,w in src}
   return reduce(xor,[reg[x] for x in xs],0)
  seq+=[f'HMR q{w} b{h}']+lt.guard(h,lt.correct({s:v for v,s in src[1:] if s!=w},fromw(a)&fromw(b)))
  src.pop()
 return [f'HMR q{dest} b{j}']+lt.guard(j,seq),cost+1
def complete():
 ops,m,_=lt.make([14,16,18,9,7,4,3,21])
 assert set(m)-set(lt.EXIT)=={1,6}
 c=11
 for i,j,ids,terms in [(1,2107,E+[6],[(8,16),(32,4120),(2241,12408),(1281,28856,128)]),(6,2142,E,[(32,64),(128,1281),(513,5505,2144)])]:
  add,k=branch(m,i,j,lt.free(m),ids,terms)
  print('measure B',i,'HMR b',j,'if one paid',k)
  ops+=add;c+=k/2
 assert c==14.5 and set(m)==set(lt.EXIT)
 return ops,m
if __name__=='__main__':
 t,s,u,v=proof.load()
 ops,m=complete()
 st=proof.check_layout(t,s,u,v,ops,m,complete=True)
 assert st.q==u.q and st.sign==u.sign and st.rot==u.rot and st.stack==u.stack
 ops+=lt.finish(m)
 Path('local.txt').write_text('\n'.join(ops)+'\n')
 print('instructions',len(ops),'HMR lines',len(st.hmr))
 print('PASS data, sign, stack, rot, restored aux and live classical bits')
 print('all inputs',proof.sym.N,'all measurement histories. Local only. Expected total 14.5 vs 13.25. Rejected.')
