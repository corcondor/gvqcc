"""Refit phase margin on the exact 33 rotation-control columns."""
import hashlib,json,random,sys
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scan import rows,vals,MOD
from cost import read,write
from verify_submission_invsqrt import reference_values,ProblemSpecInvSqrt
SIZE=2**64
SCALE=1e12
def get_cols(N=MOD,mode=0):
    xs=np.arange(1,N+1,dtype=np.uint64)
    ONE=(1<<N)-1
    q=[int.from_bytes(np.packbits((xs>>j)&1,bitorder='little').tobytes(),'little') for j in range(22)]+[0]*14
    r=random.Random(17903+mode); b={}; stack=[1]; sign=0
    C=[]; angles=[]; fixed=[]
    for i,(o,w,k,j) in enumerate(vals):
        c=1 if j is None else b.get(j,0)
        if o==1:
            if j is None:stack.pop()
            else:stack.append(stack[-1]&c)
            continue
        if not stack[-1]&c:continue
        if o==80:q[w[0]]=0;b[k]=(mode&1 if mode<=1 else r.getrandbits(1))
        elif o==66:b[k]=1-b.get(k,0)
        elif o in (64,65):b[k]=o-64
        elif o in (17,33,49):
            prod=ONE
            for a in w[:-1]:prod&=q[a]
            q[w[-1]]^=prod
        elif o in (34,50):
            u,v=w[-2:];d=(q[u]^q[v])&(ONE if o==34 else q[w[0]])
            q[u]^=d;q[v]^=d
        elif o in (0,16,32,48):
            prod=ONE
            for a in w:prod&=q[a]
            sign^=prod
        elif o==19:
            angle=F(int.from_bytes(rows[i][-1],'little'),2**127)
            prod=q[w[0]]
            if angle%F(1,4):
                angles.append((i,angle)); C.append(prod)
            else:fixed.append((angle,prod))
        else:raise ValueError((i,o))
    unpack=lambda p: np.unpackbits(np.frombuffer(p.to_bytes((N+7)//8,'little'),dtype=np.uint8),bitorder='little')[:N]
    A=np.array([unpack(p) for p in C]).T.copy()
    assert len(angles)==33
    # All phases kept modulo one turn in native 128-bit units before rounding.
    u=np.zeros(N,dtype=np.uint64); frac_err=np.zeros(N,np.int64)
    for a,p in fixed+list(zip([v for _,v in angles],C))+[(F(1),sign)]:
        num=(a*2**127).numerator
        # floor then 31 fractional bits, enough to resolve the exact native rounding
        # for these angles; check with a verifier before adopting.
        u+=np.uint64((num>>64)%SIZE)*unpack(p).astype(np.uint64)
        frac_err+=(np.int64((num%(2**64))>>24))*unpack(p).astype(np.int64)
    u+=((frac_err+2**39)>>40).astype(np.uint64)
    return angles,A,u
def run():
    angles,A,orig=get_cols()
    target,tol=reference_values(ProblemSpecInvSqrt.for_n_p(10),np.arange(1,MOD+1,dtype=np.uint64))
    phase_scale=SCALE/SIZE
    e=(orig-target).view(np.int64).astype(float)*phase_scale
    h=tol.astype(float)*phase_scale
    m0=float(np.min(h-np.abs(e)))
    assert 3.18<m0<3.19,m0
    I=np.argsort(h-abs(e))[:256]
    obj=np.r_[np.zeros(33),-1.]
    for it in range(40):
        X=A[I].astype(float)
        coef=np.c_[np.r_[X,-X],np.ones(2*len(I))]
        yy=np.r_[h[I]-e[I],h[I]+e[I]]
        sol=linprog(obj,A_ub=coef,b_ub=yy,bounds=[(-1000,1000)]*33+[(0,None)],method='highs')
        assert sol.success,sol.message
        phase=e.copy()
        for j,x in enumerate(sol.x[:33]):phase+=A[:,j]*x
        slack=h-np.abs(phase);cur=float(slack.min())
        print(it,len(I),m0,cur,float(sol.x[-1]),flush=True)
        if cur+1e-6>=sol.x[-1]:break
        I=np.union1d(I,np.argpartition(slack,128)[:128])
    m=cur/SCALE
    info=dict(old_margin=m0/SCALE,new_margin=m,lp_upper=float(sol.x[-1])/SCALE,rounds=it+1,worst_margin_x=int(np.argmin(slack))+1,estimated_saving=36*33*.56/4*np.log2(cur/m0))
    if cur>m0:
        head,reg,z=read(Path('combined36.kmb').read_bytes())
        for (i,a),delta in zip(angles,sol.x[:33]):
            num=(int(a*2**127)+round(float(delta)/SCALE*2**128))%(2**128)
            z[i]=z[i][:-1]+(num.to_bytes(16,'little'),)
        raw=write(head,reg,z);Path('margin36.kmb').write_bytes(raw)
        info['sha256']=hashlib.sha256(raw).hexdigest()
    Path('margin.json').write_text(json.dumps(info,indent=2)+'\n')
if __name__=='__main__':run()
