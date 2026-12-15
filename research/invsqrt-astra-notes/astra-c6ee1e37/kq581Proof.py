"""All x and all histories. Exact Z8 comparison of redistributed Z_POWs in the changed interval."""
from formal581 import *
from decimal import Decimal
from kq581Build import PARENT
import json
def angles(rs):
 out=[{} for i in range(3)];T=0
 for a,g,v in rs:
    h=mul(g,v);y=Decimal(a)*4
    w=int(y);assert y==w and 0<=w<8 and g==one
    T+=w&1
    for bit in range(3):
       if w>>bit&1:
          c=h
          for j in range(bit,3):
              z=mul(out[j],c);out[j]=add(out[j],c);c=z
 return out,T
def proof(p,n):
    h=sha(p);assert h==PARENT
    L,D=842,7354
    l=read(p);a=read(n);U=D+len(a)-len(l)
    assert l[:L]==a[:L] and l[D:]==a[U:]
    Q=[{0:plane(i)}for i in range(22)]+[{}for _ in range(14)]
    B=[{}for _ in range(6112)]
    Q,B,*_=replace(l[:L],Q,B,L)
    q,b,f,r,v,_,_=replace(l[L:D],Q,B,0)
    q1,b1,f1,r1,v1,_,_=replace(a[L:U],Q,B,0)
    print('PARENT',h,'CANDIDATE',sha(n),flush=True)
    print('different data',[(i,sum(m.bit_count()for m in add(q[i],q1[i]).values()))for i in range(36)if q[i]!=q1[i]])
    diff=[i for i in range(6112)if b[i]!=b1[i]]
    print('different register bits',diff)
    print('old phase ANF',len(f),'new',len(f1),'nonzero phase differences',[(indices(k),m.bit_count())for k,m in add(f,f1).items()][:14])
    print('deleted paid clock, distribution, expectation',cost(v-v1))
    print('inserted paid clock, distribution, expectation',cost(v1-v))
    ang,t=angles(r);ang1,t1=angles(r1)
    print('changed T',t,t1,'angle differences', [sorted((indices(k),m.bit_count())for k,m in add(a,c).items()) for a,c in zip(ang,ang1)])
    assert q==q1 and f==f1 and ang==ang1
    assert cost(v-v1)[2]-cost(v1-v)[2]==1 and t1-t==3
    for i in diff:assert not any(f'b{i}'in s.split()for s in l[D:])
    print('PASS all',N,'inputs x all formal raw HMR histories. Old - new expected paid',cost(v-v1)[2]-cost(v1-v)[2])
    info={'status':'PASS','parent':h,'candidate':sha(n),'inputs':N,'all_formal_hmr':True,'phase_difference':0,'quantum_data_difference':0,'dead_coins':diff,'paid_delta':-1.0,'t_delta':t1-t,'cost_delta':-36+9*(t1-t),'parent_scope':[L+1,D],'child_scope':[L+1,U]}
    Path(n).with_suffix('.symbolic.json').write_text(json.dumps(info))
if __name__=='__main__':proof(*sys.argv[1:] if len(sys.argv)>1 else ('child484.kmb','child581.kmb'))

