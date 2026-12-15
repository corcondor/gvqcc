from kq719 import *
obs,ops,sol=block()
src,filtered=get()
f=open("ops720.rs","w")
def wr(x):print(x,file=f)
def xf(x):return '('+('^'.join('a'+str(k)for k in sl(x))or '0')+')'
wr('const TT:[[u16;36];'+str(len(filtered))+']='+str([list(t) for d,t in filtered])+';')
wr('const DD:[u64;'+str(len(filtered))+']='+str([d for d,t in filtered])+';')
wr('const OI:[usize;56]='+str([i for i,x,y,w in ops])+';')
wr('#[inline(never)] fn back(t:&[u16;36],u:u128,g:u16)->Option<[u16;36]>{')
for j,k in enumerate(obs):wr(f'let a{j}=t[{k}];')
wr(f'let a{len(obs)}=0u16;let a{len(obs)+1}=g;')
for j,(i,x,y,w)in enumerate(ops):
 n=f'a{j+len(obs)+2}'
 wr(f'let {n}=prd({xf(x)},{xf(y)},(u>>{2*j})as u16);')
 if w is not None:wr(f'if {n} != {xf(w)}{{return None}}')
wr('Some(['+','.join(xf(a)for a in sol)+'])}')
for i,g,p,h,q,b in replay(xx,0,4554):
 if i in (1352,2807,3921,4554):wr(f'const Q{i}:[u16;36]='+str([norm(x)for x in q])+';')
f.close()

