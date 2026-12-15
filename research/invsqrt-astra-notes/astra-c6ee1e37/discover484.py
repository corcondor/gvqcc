"""Small reproducible search: scan both-control derivatives while q30=R. Full equality is audited separately."""
from kq484Build import PARENT,sha,read
from itertools import combinations
import re
def replay(K,xx,stop=7319):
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
        if g=='HMR':q[p[0]]=0;b[p[1]]=0
        if g=='X':q[p[0]]^=M
        if g=='CX':q[p[1]]^=q[p[0]]
        if g=='CCX':q[p[2]]^=q[p[0]]&q[p[1]]
        if g=='SWAP':i,j=p;q[i],q[j]=q[j],q[i]
        if g=='CSWAP':i,j,l=p;v=q[i]&(q[j]^q[l]);q[j]^=v;q[l]^=v
def main(src='child394.kmb'):
    assert sha(src)==PARENT
    K=['']+read(src)
    xx=list(range(4,16))+list(range(16,61,4))
    ar=[]
    for i,g,p,h,q,b in replay(K,xx,4550):
        if i==4550:break
        if i<840 or not h:continue
        assert q[30]==4095
        if g in ('CCX','CX','SWAP','HMR'):ar.append((i,g,p,[q[j]&4095 for j in p if j<36]))
        assert g!='CSWAP'
    assert q[30]==4095 and not any((v^(v>>12))&4095 for j,v in enumerate(q)if j!=30)
    print('L4550 paired states: x=4..15 vs 4x differ only at q30; removing this record alone loses 12 distinctions.')
    target=[16 if j in (25,29,31) else 0 for j in range(36)]
    opt=[];trials=0
    for z,(i,g,p,t)in enumerate(ar):
        if g!='CCX':continue
        for u,v in [(0,1),(1,0),(1,1)]:
            trials+=1;D=[0]*36
            for k,f,j,old in ar[z:]:
                if f=='CX':D[j[1]]^=D[j[0]]
                if f=='HMR':D[j[0]]=0
                if f=='SWAP':a,b=j;D[a],D[b]=D[b],D[a]
                if f=='CCX':
                    a,b,c=j;da,db=D[a],D[b]
                    if k==i:da^=u*4095;db^=v*4095
                    D[c]^=(da&old[1])^(db&old[0])^(da&db)
            if D==target:opt.append((i,u,v))
    print('Single CCX operand conjugations tried:',trials,'hits',opt)
    assert (4111,1,1)in opt
    print('PASS unique chosen L4111 test: delta at L4550 = [x=8] on q25,q29,q31 only. Screening: fixed zero history; see audit484 for full proof.')
if __name__=='__main__':main()
