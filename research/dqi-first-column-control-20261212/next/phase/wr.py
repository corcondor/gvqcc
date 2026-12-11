"""Phase on D*,W. Standard field coefficients for W(x) = sum W_i x^(2i).
The KMB linearizes this with sqrt(W_i) and squares back in the public masks.
"""
import sys
sys.dont_write_bytecode=True
import phase as p, tower as t
from phase import m,LG,prod,cc,X,cx,ki,K,F,form,bits,compose,delta,inverse,power
from tower import H,L,hi,li,epsilon,T3,rep,scalar_add
from pathlib import Path
import json,time
HERE=Path(__file__).resolve().parent
B=49140
def erase(inputs,target,num,fn):
    # Degree <= 2 map over GF(2): recover the square-free coefficients.
    linear=[fn(1<<j) for j in range(len(inputs))]
    assert fn(0)==0
    pairs=[(j,k,fn((1<<j)^(1<<k))^linear[j]^linear[k])
           for j in range(len(inputs)) for k in range(j)]
    for u in range(1<<len(inputs)):
        z=p.xor(linear[j] for j in bits(u))
        z^=p.xor(zjk for j,k,zjk in pairs if (u>>j)&(u>>k)&1)
        assert fn(u)==z
    out=[]
    for h in range(num):
        out.append((80,target+h,B))
        out.extend((144,inputs[j],B) for j,k in enumerate(linear) if k>>h&1)
        out.extend((160,inputs[j],inputs[k],B) for j,k,w in pairs if w>>h&1)
    return out
def core():
    # q420 = z = sqrt(W(x)) in tower coordinates.
    z,n,v,t0,b,r=420,851,857,860,863,866
    flip=[X(i) for i in range(12)]
    ladder=[cc(0,1,840)]+[cc(839+i,1+i,840+i) for i in range(1,11)]
    clear=[]
    for _,a,d,s in reversed(ladder):
        clear.extend([(80,s,B),(160,a,d,B)])
    norm=p.linprod(z,z+6,n)
    norm+=scalar_add([ki[m(k,k)] for k in K],z,n)
    norm+=scalar_add([ki[m(delta,m(k,k))] for k in K],z+6,n)
    norm+=rep(n,hi,K)
    norm3=[op for mask,w in T3 for op in p.block(form(n,mask),form(n+3,mask),form(v,w))]
    norm3+=scalar_add([li[m(k,k)] for k in L],n,v)
    norm3+=scalar_add([li[m(epsilon,m(k,k))] for k in L],n+3,v)
    inv=scalar_add([li[power(l,6)] for l in L],v,t0)
    for i in range(3):
        for j in range(i):
            out=li[power(L[i]^L[j],6)^power(L[i],6)^power(L[j],6)]
            inv.extend(p.block((v+i,),(v+j,),form(t0,out)))
    gate=[cc(850,t0+i,b+i) for i in range(3)]
    sw=[cx(n+3+i,n+i) for i in range(3)]
    times=sw+[op for u in (0,3) for mask,w in T3
              for op in p.block(form(n+u,mask),form(b,mask),form(r+u,w))]+sw
    parts=dict(root=flip+ladder,norm=norm,subfield_norm=norm3,
               inverse_GF8=inv,gate=gate,masked_inverse=times)
    ops=[];report={}
    for name,gates in parts.items():
        report[name]=sum(a[0]==49 for a in gates)
        ops+=gates
    wires=lambda k,n:list(range(k,k+n))
    close=erase(wires(n,6)+wires(b,3),r,6,
                lambda u:hi[m(power(compose(H,u&63),8),compose(L,u>>6))])
    close+=erase([850]+wires(t0,3),b,3,lambda u:(u>>1)*(u&1))
    close+=erase(wires(v,3),t0,3,lambda u:li[power(compose(L,u),6)])
    close+=erase(wires(n,6),v,3,lambda u:li[power(compose(H,u),9)])
    close+=erase(wires(z,12),n,6,lambda u:hi[power(compose(F,u),65)])
    close+=clear+flip
    return ops,close,report

def phase(x):
    z,r=420,866
    invx2=inverse(m(x,x));offset=12*LG[x]
    for i,f in enumerate(F):
        cf=m(power(f,128),invx2)
        for j,k in enumerate(H):
            for bit in bits(m(cf,m(k,k))):yield (160,z+i,r+j,offset+bit)
def build():
    st=time.monotonic()
    p.lambdas=[prod(range(1<<i)) for i in range(6)]
    wr=p.Writer()
    # Square root map is linear over GF(2). On input W_i are standard polynomial coordinates.
    sqr_root=[power(1<<i,2048) for i in range(12)]
    mat=p.linear_map([p.dual(1<<j,sqr_root) for j in range(12)])
    pre=[cx(12*i+a,12*i+b) for i in range(35,70) for a,b in mat]+p.prelude()
    wr.emit(pre)
    left,right,budget=core()
    def walk(k,start,end):
        last=0;stride=1<<k
        for x in range(start,end,stride):
            wr.emit(p.step(k,x^last));last=x
            if k:walk(k-1,x,x+stride)
            elif x:
                wr.emit(left);wr.emit(phase(x));wr.emit(right)
        wr.emit(p.step(k,last))
    walk(5,0,4096)
    wr.emit(pre[::-1]);wr.emit([(64,B)])
    info=wr.finish(HERE/'wr.kmb',872,B+1)
    info['counts']['HMR']=wr.cols[1].count(80)
    info['counts']['BIT_STORE0']=wr.cols[1].count(64)
    info['counts']['Z_conditioned']=wr.cols[1].count(144)
    assert info['paid']==sum(budget.values())*4095
    assert sum(info['counts'].values())==info['ops']
    info['paid_per_point']=budget
    print('build',time.monotonic()-st,info,flush=True)
    (HERE/'wr_build.json').write_text(json.dumps(info,indent=2)+'\n')
if __name__=='__main__':build()
