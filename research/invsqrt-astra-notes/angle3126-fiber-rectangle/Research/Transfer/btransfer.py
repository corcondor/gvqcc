from entry import *
def transfer(k):
 p=Base(k);a,b,c=p.ex
 G=p.G;g=[rx(x,b) for x in G]
 gv=[*g[:23],*[rx(x,0)&C for x in G[23:67]]]+[0]*(len(G)-67)
 for i in range(67,91):
  u,v=p.M[i-17][4:]
  gv[i]=apply(gv,u)&apply(gv,v)
 p.g=gv;p.b=b
 p.t0=[i for i,(_,x,y,z,*_) in enumerate(p.M)if i>=p.h and not z&~mx[b]][0]
 m=[]
 for i in range(6,len(p.M)):
  _,x,y,z,u,v=p.M[i]
  h=gv[i+17] if i<p.h else 0 if i==p.t0 else apply(gv,u)&apply(gv,v)
  m.append(rx(z,b)^h)
 p.loss=tomat(XX(spread(x,s,76) for x,s in zip(m,p.S[6:])),30)
 return p
if __name__=='__main__':
 for k in [2,3,4,6,8,12]:
  p=transfer(k);s=p.S[p.t0]
  print(k,'b',p.b,'change',[(hex(x),y) for x,y in Counter(p.loss).most_common(6)],'zero',p.loss.count(0),'ones',p.loss.count(s),hex(s))
