from formal581 import read,sha
from pathlib import Path
K=['']+read('child484.kmb');assert sha('child484.kmb').startswith('450d89f3')
def replay(xx,raw,stop=18000):
    q=[sum(((x>>j)&1)<<i for i,x in enumerate(xx))for j in range(22)]+[0]*14
    b=[0]*6112;M=(1<<len(xx))-1;u=1;st=[]
    for k,s in enumerate(K[1:stop+1],1):
        w=s.split();g=w[0]
        if g in ('APPEND_TO_REGISTER','REGISTER'):continue
        h=u
        if 'if'in w:h&=b[int(w[-1][1:])];w=w[:-2]
        if g=='PUSH_CONDITION':st.append(u);u=h;continue
        if g=='POP_CONDITION':u=st.pop();continue
        if g=='Z_POW':continue
        p=[int(x[1:])for x in w[1:]]
        yield k,g,p,h,q,b
        if not h:continue
        if g=='BIT_INVERT':b[p[0]]^=1
        if g=='HMR':q[p[0]]=0;b[p[1]]=(raw>>p[1])&1
        if g=='X':q[p[0]]^=M
        if g=='CX':q[p[1]]^=q[p[0]]
        if g=='CCX':q[p[2]]^=q[p[0]]&q[p[1]]
        if g=='SWAP':i,j=p;q[i],q[j]=q[j],q[i]
        if g=='CSWAP':i,j,l=p;v=q[i]&(q[j]^q[l]);q[j]^=v;q[l]^=v

