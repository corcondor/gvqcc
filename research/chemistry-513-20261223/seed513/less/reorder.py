from init513 import *
from collections import Counter
def s4_exact(U_free, hv_K, cH_K, x0, tgt0, hu_f8, hv_f8, coeff_H_f8, tms):
    hu0, hv0, cH0 = eval_vec(x0, hu_f8, hv_f8, coeff_H_f8)
    U_ev = [eval_vec(u, hu_f8, hv_f8, coeff_H_f8) for u in U_free]
    for m in range(1 << len(U_free)):
        hu = hu0; hv = hv0; cH = cH0
        for b in ids(m):
            hu ^= U_ev[b][0]; hv ^= U_ev[b][1]; cH ^= U_ev[b][2]
        rhs = tgt0 ^ cH ^ apply(tms,hu&hv)
        B_lin = {}
        for e,vec in enumerate(hv_K):
            add(B_lin,cH_K[e]^apply(tms,hu&vec),1<<e)
        rem, cm = red(B_lin, rhs)
        if rem==0:return m,cm

def zpts(V, pts):
    m=tensor(sum(1<<(pt-1) for pt in pts),(1<<30)-1)
    return [apply(V,k) for k in null([x&m for x in V])]
Z67 = zpts(V_perp, [6,7]); Z45 = zpts(V_perp, [4,5])
def eval_p(P,pt):return [sum((1<<j) for j in range(30) if (((p>>(7*j))&pt).bit_count()&1)) for p in P]
def specialize(gates,BW):
    coeff_L=M_f8[0]^XX(tensor(pu&pv,t)for pu,pv,t in gates)
    hu_f8=[0]*94;hv_f8=[0]*94
    for r,row in enumerate(M_f8):
        rem,m=red(BW,row^M_f8[0]);assert not rem
        for i in ids(m):
            (hu_f8 if i&1 else hv_f8)[i>>1]|=1<<r
    um_t=[hu_f8[i]|(pt2L7(gates[i][0])<<n_f8)for i in range(94)]
    vm_t=[hv_f8[i]|(pt2L7(gates[i][1])<<n_f8)for i in range(94)]
    fix17_t=list(fix14_f8)+[1<<(n_f8+b)for b in range(3)]
    rk_r=rank(fix17_t+[v for i in range(31,94)for v in (um_t[i],vm_t[i])])
    counts['rank',rk_r]+=1

    coeff_H_f8=[to_rows(dat,n_f8)^XX(hu_f8[i]&hv_f8[i]for i,(_,_,t)in enumerate(gates)if (t>>j)&1)for j,dat in enumerate(data30)]
    K_hv=orth(fix14_f8+hu_f8,n_f8)
    E_lo={lo:[XX(hu_f8[i] for i,(pu,pv,t) in enumerate(gates) if ((t>>j)&1) and ((pv>>(lo-1))&1))for j in range(30)]for lo in [1,2,3]}
    tms=[g[2] for g in gates]
    hvK=[sum((((hv_f8[i]&e).bit_count()&1)<<i)for i in range(94))for e in K_hv]
    cHK=[sum((((coeff_H_f8[j]&e).bit_count()&1)<<j)for j in range(30))for e in K_hv]
    x_s4={}
    for r in range(n_f8,136):
        d=rows[r];a0=d[0]
        A=list(fix14_f8);b=[((v>>r)&1)for v in fix14_136]
        for lo in [1,2,3]:
            for j in range(30):
                A.append(E_lo[lo][j])
                b.append(((data30[j]>>d[lo])&1)^((data30[j]>>a0)&1)^((coeff_L>>(7*j+lo-1))&1))
        x0,nulls=solve_gf2(A,b,n_f8)
        if x0 is None:counts['linear',r]+=1;return
        Bk=bs(K_hv);Uf=[]
        for nv in nulls:
            if add(Bk,nv)[0]:Uf.append(nv)
        tgt0=sum((((data30[j]>>a0)&1)<<j)for j in range(30))
        res=s4_exact(Uf,hvK,cHK,x0,tgt0,hu_f8,hv_f8,coeff_H_f8,tms)
        if res is None:counts['quadratic',r,len(Uf),len(hvK)]+=1;return
        m,cm=res;xs=x0^apply(Uf,m)^apply(K_hv,cm)
        x_s4[r]=xs
    fixed=fix17_t+[w for i in range(36,94)for w in(um_t[i],vm_t[i])]
    ann=orth(fixed,139)
    # Every pair annihilates at least 2^(d-2)-1 nonzero functionals.
    # d>=4, so some functional covers at least 8 pairs of the 36.
    best=[]
    for mask in range(1,1<<len(ann)):
        q=apply(ann,mask)
        free=[i for i in range(36) if not ((um_t[i]&q).bit_count()&1 or (vm_t[i]&q).bit_count()&1)]
        if len(free)>len(best):best=free
    assert len(best)>=8
    # Prefer a 5-tuple lowering the rank further, if available.
    import itertools
    Bf=bs(fixed)
    reduced=[(red(Bf,a)[0],red(Bf,b)[0])for a,b in zip(um_t,vm_t)]
    chosen=min(itertools.combinations(best,5),key=lambda v:rank([z for i in v for z in reduced[i]]))
    order=[i for i in range(36) if i not in chosen]+list(chosen)+list(range(36,94))
    rk_r=rank(fixed+[w for i in chosen for w in(um_t[i],vm_t[i])])
    assert rk_r<=138
    gates=[gates[i]for i in order];hu_f8=[hu_f8[i]for i in order];hv_f8=[hv_f8[i]for i in order]
    return dict(bank=BANK,sd=sd,sh=sh,rk_r=rk_r,original_order=order,gates=gates,coeff_L=coeff_L,hu_f8=hu_f8,hv_f8=hv_f8,coeff_H_f8=coeff_H_f8,x_s4=x_s4,rows=rows,fix14_211=fix14_211,p1_211=to_rows(p1_1219,nr),p2_211=to_rows(p2_1219,nr),p3_211=to_rows(p3_1219,nr))

def verify(D):
    gl=D['gates'];ms=D['x_s4']
    assert all(not ((pt2L7(a)|pt2L7(b))&8)for a,b,t in gl[:36])
    assert all(a&7==0 for a,b,t in gl)
    for r in range(136):
        z=ms[r] if r in ms else 1<<r
        hu,hv,ch=eval_vec(z,D['hu_f8'],D['hv_f8'],D['coeff_H_f8'])
        for lo,addr in rows[r].items():
            v=ch
            if lo:v^=sum(((D['coeff_L']>>(7*j+lo-1))&1)<<j for j in range(30))
            for i,(a,b,t) in enumerate(gl):
                if (hu>>i&1)^(bool(lo and a>>(lo-1)&1)):
                    if (hv>>i&1)^(bool(lo and b>>(lo-1)&1)):v^=t
            assert v==sum((v>>addr&1)<<j for j,v in enumerate(data30))
counts=Counter()
