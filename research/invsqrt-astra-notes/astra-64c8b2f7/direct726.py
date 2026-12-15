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
    h=sha(p);assert h=='c6ee1e373e6d5b754551fa3a6b1f23540261e30aa1ca2c8f449f5bd089ba7ad0'
    L,D=842,9991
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
    small=lambda x:Decimal(x[0])*4==int(Decimal(x[0])*4)
    rs=[x for x in r if small(x)];rs1=[x for x in r1 if small(x)]
    big=[x for x in r if not small(x)];big1=[x for x in r1 if not small(x)]
    print('large rotations',len(big),len(big1),big==big1);assert big==big1
    print('old phase masks',[(a,u==one,list((indices(k),z.bit_count(),z&7)for k,z in h.items()))for a,u,h in rs])
    print('new phase masks',[(a,u==one,list((indices(k),z.bit_count(),z&7)for k,z in h.items()))for a,u,h in rs1])
    assert [a for a,u,y in rs1]==['0.25','1.5','0.5','0.5','1.75']
    j0,h,rr,j,q3=[v for a,u,v in rs1]
    assert h.keys()==j.keys()==j0.keys()==q3.keys()=={0}
    assert add(h,j)=={0:1} and h[0]&1 and not j[0]&1
    assert add(j0,q3)=={0:4} and q3[0]&4 and not j0[0]&4
    print('Integer differences x1 and x3 confirmed')
    ang,t=angles(rs);ang1,t1=angles(rs1)
    print('changed T',t,t1,'angle differences', [sorted((indices(k),m.bit_count())for k,m in add(a,c).items()) for a,c in zip(ang,ang1)])
    assert q==q1 and f==f1 and ang==ang1
    assert cost(v-v1)[2]-cost(v1-v)[2]==1 and t1-t==0
    for i in diff:assert not any(f'b{i}'in s.split()for s in l[D:])
    print('PASS all',N,'inputs x all formal raw HMR histories. Old - new expected paid',cost(v-v1)[2]-cost(v1-v)[2])
    info={'status':'PASS','parent':sha(p),'candidate':sha(n),'A_popcount':h[0].bit_count(),'B_popcount':j[0].bit_count(),'A_XOR_B':1,'D_XOR_E':4,'matched_general_rotations':len(big),'inputs':N,'all_formal_hmr':True,'phase_difference':0,'quantum_data_difference':0,'dead_coins':diff,'paid_delta':-1.0,'t_delta':t1-t,'cost_delta':-36+9*(t1-t),'parent_scope':[L+1,D],'child_scope':[L+1,U]}
    Path(n).with_suffix('.direct.json').write_text(json.dumps(info))
if __name__=='__main__':proof(*sys.argv[1:] if len(sys.argv)>1 else ('child599.kmb','child726.kmb'))

