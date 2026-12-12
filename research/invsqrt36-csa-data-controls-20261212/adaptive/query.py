from universal import *
def dual(U):
 e=set(span(U))
 ker=[h for h in range(1,512)if all((h&x).bit_count()%2==0 for x in U)]
 return [d^(d<<1) for d in rref(ker)]
if __name__=='__main__':
 for j,L in candidates():
  for u in L:
   v=j+1+get(u,0)[0]
   if v<=10.125:print(v,dual(u),u)
