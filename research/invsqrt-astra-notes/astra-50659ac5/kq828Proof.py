"""All x and all histories. Exact Z8 comparison of redistributed Z_POWs in the changed interval."""
from formal581 import *
from decimal import Decimal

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
    assert sha(n)=='50659ac594bfea6b4bdc80ddba14ba71c2f7f462735e4a876d1d82b9fc8848d8'
    h=sha(p);assert h=='64c8b2f7ecf0c1775db144f781d82cb26e9bb0a9137b1625d4f7795d38186374'
    L,D=203,20060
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
    assert [(a,u,y)for a,u,y in rs if u!=one]==[(a,u,y)for a,u,y in rs1 if u!=one]
    rs=[z for z in rs if z[1]==one];rs1=[z for z in rs1 if z[1]==one]
    ang,t=angles(rs);ang1,t1=angles(rs1)
    print('changed T',t,t1,'angle differences', [sorted((indices(k),m.bit_count())for k,m in add(a,c).items()) for a,c in zip(ang,ang1)])
    # Bit two of the Z8 exponent is exactly the relative Boolean sign channel.
    f0=add(f,ang[2]);f2=add(f1,ang1[2]);print('merged sign mismatches',len(add(f0,f2)), 'pure-sign difference', [(indices(x), v.bit_count(),hex(v&32767)) for x,v in add(f,f1).items()])
    assert q==q1 and b==b1 and f0==f2 and ang[:2]==ang1[:2]
    assert cost(v-v1)[2]-cost(v1-v)[2]==1 and t1-t==0
    for i in diff:assert not any(f'b{i}'in s.split()for s in l[D:])
    print('PASS all',N,'inputs x all formal raw HMR histories. Old - new expected paid',cost(v-v1)[2]-cost(v1-v)[2])
    info={'status':'PASS','parent':sha(p),'candidate':sha(n),'matched_general_rotations':len(big),'inputs':N,'all_formal_hmr':True,'phase_difference':0,'quantum_data_difference':0,'dead_coins':diff,'paid_delta':-1.0,'t_delta':t1-t,'cost_delta':-36+9*(t1-t),'parent_scope':[L+1,D],'child_scope':[L+1,U]}
    Path(n).with_suffix('.direct.json').write_text(json.dumps(info))
if __name__=='__main__':proof(*sys.argv[1:] if len(sys.argv)>1 else ('child726.kmb','child828.kmb'))

