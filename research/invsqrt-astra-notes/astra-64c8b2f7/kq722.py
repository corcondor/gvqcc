from kq721 import *
import ast
hits=[ast.literal_eval(s[s.index('['):s.index(']')+1])for s in Path('r720.log').read_text().splitlines()if s.startswith('hit ')]
hits.append(next([norm(x)for x in q]for i,g,p,h,q,b in replay(xx,0,3921)if i==3921))
f=open("ops722.rs","w")
def wr(x):print(x,file=f)
QQ=1<<36
def sf(x):return '('+('^'.join('q['+str(k)+']'if k<36 else 'p['+str(k-36)+']' for k in sl(x))or '0')+')'
wr('const GO:[[u16;36];'+str(len(hits))+']='+str(hits)+';')
wr('const KEY:[usize;18]='+str(A)+';')
wr('fn fill(q:&Q,t:&Q,k:usize,w:&mut Row){match k{')
for j,(t,op,q)in enumerate(chunks()):
 assert all(x>>36==y>>36==(1<<h)-1 for h,(i,x,y)in enumerate(op))
 wr(f'{j}=>{{w.n={len(op)};')
 for n,(i,x,y)in enumerate(op):
    wr(f'w.x[{n}]={sf(x%QQ)};w.y[{n}]={sf(y%QQ)};')
 l=op[-1][0];aux=int(K[l+2].split()[1][1:]);assert K[l+2]==f'CX q{aux} q{t}',(l,K[l+2])
 base=q[t]^q[aux];assert base>>36==(1<<len(op))-1
 wr(f'w.v=t[{t}]^{sf(base%QQ)}; }},')
wr('_=>panic!()}}')
wr('fn step(q:&Q,k:usize,w:&Row,u:u16)->Q{let mut p=[0u16;8];let mut c=0; for j in 0..w.n {let val=prd(w.x[j]^c,w.y[j]^c,u>>(2*j));p[j]=val;c^=val;} debug_assert!(c==w.v);let mut y=*q;match k{')
for j,(t,op,q)in enumerate(chunks()):
 wr(f'{j}=>{{')
 for k,v in enumerate(q):
    if v!=1<<k:wr(f'y[{k}]={sf(v)};')
 wr('},')
wr('_=>panic!()}y}')
wr('fn prefix(u:[u128;3])->Q{let mut q=Q1352;')
j=0
for i,g,p in ev:
 if not 1352<=i<2807:continue
 if g=='CCX':
    a,b,h=p;wr(f'q[{h}]^=prd(q[{a}],q[{b}],(u[{j//64}]>>{2*(j%64)})as u16);');j+=1
 if g=='CX':wr(f'q[{p[1]}]^=q[{p[0]}];')
 if g=='HMR':wr(f'q[{p[0]}]=0;')
wr('q}')
f.close()

