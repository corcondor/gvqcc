from cut import *
def write(k):
 M,V,Y,G,K,*_=build(k); T=orth(K,190);p=list(G.values())
 F=[a for a in p if len(a)==1 and rank([x for r in p if r is not a for j in r for x in j])<190]
 Q=orth(T+[j for a in F for j in a[0]],190);H=mat(Q,190)
 out=open(here/f'hyper{k}.txt','w')
 print(len(Q),len(p),len(T),file=out)
 def w(x):return ' '.join(str(x>>(64*i)&((1<<64)-1))for i in range(3))
 for a in sorted(p,key=len):
  print(len(a),file=out)
  for x,y in a:print(apply(H,x),apply(H,y),w(x),w(y),file=out)
 for t in T:print(w(t),file=out)
if __name__=='__main__':
 for k in banks:write(k)
