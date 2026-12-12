"""Independent bit-packed check on all legal x. Original circuit by Syed Asad Ali."""
from theorem import *
from expected import count
import math
def prove():
 for i,gate,w,bit,cond,q,enabled,b,stack in replay(N,allzero=True):
  if i-24==15750:break
 X,A,U,V,F,t,T,delta=data(q)
 W,r,y,p,s,a,e,j,G,q23,q4=X
 H=(G^W)&(p^s^a)
 u=U^(e&G)
 v=(A^e^s)&(u^G^s^y)
 f=((r^s^G^u)&(y^s^G^u^v))^((W^e^u)&(s^G^u^v))
 v0=a^(s&y)^(y&e)^(p&s)^(p&a)^(p&G)^(u&(p^a^G))
 u0=W^(s&p)^(a&p)^j^(p&j)^e^(e&s)^(e&j)^(H&j)^(e&G)^((p^j)&e&(p^H))
 assert f==F and v==(v0^T) and u==u0 and G==(q23&s)
 print('x',N,'U changed',(u^U).bit_count(),'V changed',(v^V).bit_count(),'F and signs exact')
 # Only permit the indicated local wires after u is measured and a transfer T.
 for L,seq in [(X+[F],cub),(X+[F,H],quad),(X+[F,H],cub)]:
  B=mat(seq(L)+[T])[0]
  print('variables incl constant',len(L),seq.__name__,len(B),len(B)+int(solve(B,u)==None))
 for path in ['combined36.kmb','joint36.kmb','rank36.kmb']:
  z=count(path)
  eps=json.loads(Path('combined_default64.json').read_text())['rotation_eps']
  mean=36*(z['paid_plus_T_over_4']+33*(.56*math.log2(1/eps)+5.3)/4)
  print(path,z,'expected cost',mean)
if __name__=='__main__':prove()
