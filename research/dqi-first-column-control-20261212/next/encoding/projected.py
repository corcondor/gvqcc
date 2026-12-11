"""Remove known monic contributions and trailing fixed factors before final products."""
from encoding import *

def shifted(f,k):
    return [0]*k+f if f else []

def conv(f,g,monic_f,monic_g):
    # f*g = f0*g0 + X^i*g + X^j*f0, omitting inactive terms.
    if monic_f: assert f and f[-1]==1
    if monic_g: assert g and g[-1]==1
    x=f[:-1] if monic_f else f
    y=g[:-1] if monic_g else g
    r=a.convolution(x,y)
    if monic_f:r=add(r,shifted(g,len(x)))
    if monic_g:r=add(r,shifted(x,len(y)))
    return r

def entry(R,L,i,j):
    return add(conv(R[i][0],L[0][j],i==0,j==0),
               conv(R[i][1],L[1][j],i==1,j==1))

def split(nodes,shift):
    cut=len(nodes)//2
    L=a.solve(nodes[:cut],shift,32,False)
    rem=[(x,[a.rowdot(row,x,v) for row in L]) for x,v in nodes[cut:]]
    R=a.solve(rem,shift,32,False)
    return [[entry(R,L,i,j) for j in range(2)] for i in range(2)]

def projected(s):
    C.clear()
    f=a.transform(s,a.U)
    nodes=[(x,[value(f,x),1]) for x in [*range(1,70),0]]
    shift=[0,1]
    L=split(nodes[:35],shift)
    rem=[(x,[a.rowdot(row,x,v) for row in L]) for x,v in nodes[35:]]
    R=split(rem,shift)
    d=entry(R,L,0,0)
    w=len(d)-1
    assert 0<=w<=35 and d[-1]==1 and shift==[w,71-w]
    k=max([35,2*w]+[x for x in range(36,70) if not value(d,x)])
    # The 70th pivot is always lower, even when 2*w=70.
    H=a.prod([0]+list(range(k+1,70)))
    T=[]
    for y in R[1]:
        q,r=divrem(y,H)
        assert not r
        T.append(q)
    short=entry([R[0],T],L,1,0)
    A=mul(short,H)
    assert len(A)<=71-w and (not A or A[0]==0)
    buf=d[:-1]+pad(A[1:],70-w)
    raw=(w<<840)|sum(v<<(12*i) for i,v in enumerate(buf))
    return raw,dict(first_column=total(),inversions=C['inv'])

if __name__=='__main__':
    out=run('--standalone' in sys.argv,projected)
    ref=json.loads((Path(__file__).parent/'encoding.json').read_text())
    out['method']='Remove monic diagonal terms + strip last known linear factors from right child before first-column multiplication. Conditional coefficient maps excluded.'
    for k in ('structured','panel'):
        if k not in out:continue
        assert out[k]['sha256']==ref[k]['sha256']
        out[k]['same_105_byte_stream_as_reference']=True
    print(json.dumps(out,indent=2))
