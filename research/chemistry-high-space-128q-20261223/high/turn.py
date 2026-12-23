"""Solve erasure relations in the true 138-dimensional control space before adding p1, after selecting T."""
from compact import *
U_f8_loc=[u&M132 for u in U]+E_lo[1]
M136=(1<<128)-1
def find_chain_link(cur_136, cur_211, tail_set, n_iters=75):
    """Look for the next quadratic relation supported on a small tail."""
    prods_136 = []; prods_211 = []; Bp = bs(cur_136)
    for i in range(len(cur_136)):
        for j in range(i):
            v136 = cur_136[i] & cur_136[j]
            if red(Bp, v136)[0]: add(Bp, v136); prods_136.append(v136); prods_211.append(cur_211[i] & cur_211[j])
    B_t = dict(BH136); Q_f8 = []; Q_211 = []
    B_ex = bs( [v & M132 for v in cur_136])
    for idx, v in enumerate(prods_136):
        r, cm = red(B_t, v, 1 << idx, add=True)
        if r == 0:
            vf = apply(prods_136, cm) & M132
            if red(B_ex, vf)[0]: add(B_ex, vf); Q_f8.append(vf); Q_211.append(apply(prods_211, cm))
    B_both = {}; deps = []
    for idx, v in enumerate(cols_rem):
        r, cm = red(B_both, v, 1 << idx, add=True)
        if r == 0: deps.append(cm)
    for qi, vf in enumerate(Q_f8):
        r, cm = red(B_both, vf, 1 << (len(cols_rem) + qi), add=True)
        if r == 0: deps.append(cm)
    outside_idx = [i for i, g in enumerate(rem_gates) if g not in tail_set]
    inside_idx = [i for i, g in enumerate(rem_gates) if g in tail_set]
    out_mask = sum((3 << (17 + 2 * i)) for i in outside_idx)
    def out_gw(cm):
        m = (cm & out_mask) >> 17
        return ((m | (m >> 1)) & M_EV).bit_count()
    best_add = 99; best_cands = {}
    for it in range(n_iters):
        p1 = list(outside_idx); rng.shuffle(p1); p2 = list(inside_idx); rng.shuffle(p2)
        arr = deps[:]; piv = 0
        for gi in p1 + p2:
            for side in (0, 1):
                if piv == len(arr): break
                bit = 1 << (17 + 2 * gi + side)
                fnd = next((r for r in range(piv, len(arr)) if arr[r] & bit), -1)
                if fnd != -1:
                    arr[piv], arr[fnd] = arr[fnd], arr[piv]; pv = arr[piv]
                    for r in range(len(arr)):
                        if r != piv and (arr[r] & bit): arr[r] ^= pv
                    piv += 1
        for i in range(len(arr)):
            vi = arr[i]
            if (vi >> len(cols_rem)) != 0:
                aw = out_gw(vi)
                if aw <= best_add + 2: best_cands[vi >> len(cols_rem)] = (aw, vi)
                if aw < best_add: best_add = aw
            for j in range(i + 1, len(arr)):
                vij = vi ^ arr[j]
                if (vij >> len(cols_rem)) == 0: continue
                aw = out_gw(vij)
                if aw <= best_add + 2: best_cands[vij >> len(cols_rem)] = (aw, vij)
                if aw < best_add: best_add = aw
    out = []
    for aw, cm in sorted(best_cands.values(), key=lambda x: x[0])[:25]:
        qm = cm >> len(cols_rem)
        vf = apply(Q_f8, qm); v211 = apply(Q_211, qm)
        gs = {rem_gates[b >> 1] for b in ids((cm >> 17) & ((1 << (2 * len(rem_gates))) - 1))}
        if not red(bs(U_f8_loc+[v&M132 for v in cur_136]),vf)[0]:continue
        out.append((aw, vf, v211 & M136, v211, gs))
    return out
def make_chain(nlink,seed):
    rng.seed(seed)
    u,g,V,mc,t=json.loads((cache/'chain.json').read_text())
    t=set(t)
    Z=fix14_211[:]
    for x,y,z in g:Z.append(apply(Z,x)&apply(Z,y))
    a=fix14_136+V;b=fix14_211+[apply(Z,m)for m in mc]
    assert [x&M136 for x in b]==a
    for i in range(nlink):
        candidates=find_chain_link(a,b,t,35)
        if not candidates:return
        aw,vf,v,w,gs=candidates[0]
        assert ext136(vf)==v
        a.append(v);b.append(w);t|=gs
        log('link',i,len(t))
        if len(t)>41:return
    return b[13+len(V):],sorted(t)
def lift(v):return sum(1<<a for r in ids(v)for a in rows[r].values())
def fit(G,links,tail,trial):
    L=fix14_211.copy()
    choice=random.Random(2399147+BANK*795+trial*527)
    lifts=[]
    for j,(a,b,r) in enumerate(G):
        i1,i2=(0,0) if j<len(G)-int(os.getenv("TILT","15")) else (choice.getrandbits(1),choice.getrandbits(1))
        lifts.append([i1,i2])
        p=(apply(L,a)^(p1_211*i1))&(apply(L,b)^(p1_211*i2))
        assert p&((1<<128)-1)==r
        L.append(p)
    S=L+links
    X=[u&M132 for u in S]
    assert rank(X+E_lo[1])==len(X)+30
    kk=orth(X+hu_f8,128)
    hvk=[eval_vec(e,hu_f8,hv_f8,coeff_H_f8) for e in kk]
    assert all(not a for a,b,c in hvk)
    hv=[b for a,b,c in hvk];ch=[c for a,b,c in hvk]
    point=dict(x_s4)
    for n,r in enumerate(order):
        row=rows[r];a0=row[0]
        A=X.copy();b=[(w>>r)&1 for w in S]
        if len(row)==2:
            A+=E_lo[1]
            b.extend(((w>>a0)^(w>>row[1])^(coeff_L>>(7*j)))&1 for j,w in enumerate(data30))
        x,free=solve_gf2(A,b,128)
        assert x is not None
        tmp=bs(kk);uf=[a for a in free if add(tmp,a)[0]]
        assert len(uf)+len(kk)==len(free)
        target=sum(((w>>a0)&1)<<j for j,w in enumerate(data30))
        res=call_solve_s2(uf,hv,ch,x,target,hu_f8,hv_f8,coeff_H_f8,tms)
        if res is None:
            log('miss',trial,n,r)
            order.remove(r);order.insert(0,r)
            return
        a,b=res
        point[r]=x^apply(uf,a)^apply(kk,b)
        if n%12==0:log('row',trial,n,len(uf),len(kk))
    def extend(z):return z+sum(((z&t).bit_count()%2)<<i for i,t in point.items())
    for w in S:assert w==extend(w&M132)
    allH=[extend(1<<i)for i in range(128)]+[p1_211,p2_211,p3_211]
    assert rank(allH)==131
    hu=list(map(extend,hu_f8));hv=list(map(extend,hv_f8))
    co=list(map(extend,coeff_H_f8))
    low=[sum(1<<a for row in rows for bit,a in row.items()if bit and w>>(bit-1)&1)for w in range(128)]
    mix=[(lift(u)^low[p])&(lift(vv)^low[q])for u,vv,(p,q,t) in zip(hu,hv,gates)]
    for j,w in enumerate(data30):
        got=lift(co[j])^low[(coeff_L>>(7*j))&127]^XX(mix[i]for i,t in enumerate(tms) if t>>j&1)
        assert got==w
    log('all outputs',trial)
    return dict(lifts=lifts,bank=BANK,rows=rows,nr=nr,n_f8=n_f8,k_q=0,dimH=131,gates=gates,coeff_L=coeff_L,hu_199=hu,hv_199=hv,coeff_H_199=co,H_199=allH,U81_199=L,U144_gates=G,p1_199=p1_211,p2_199=p2_211,p3_199=p3_211,fix14_199=fix14_211,first_gates=first_gates,min_m0=33,p1_mask=0,p1_fix14_mask=0,control_cube=1,n_tail_keep=40,keep_p1=True,protect=[lift(p1_211)],low_defer=[],n_mid_noxyxz=0,vchain=[apply(L,mask)for mask in json.loads((cache/"chain.json").read_text())[3]]+links,tail=tail,partial_controls=[hu[33]])
order=list(range(128,227))
def run(nlink=3):
    save=cache/'new.json'
    for r in range(int(os.getenv('START','0')),120):
        seed=32123+BANK*717+r*601
        randomizer=random.Random(seed)
        name=cache/f'true{nlink}-{r//8}.json'
        if not name.exists():
            for j in range(20):
                result=make_chain(nlink,seed+j)
                if result:break
            assert result
            name.write_text(json.dumps(result))
        links,tail=json.loads(name.read_text())
        LL=U[:];GG=G[:]
        extra=[v&M136 for v in links]
        while len(LL)+nlink<66:
            q=orth(LL+E1_136+extra,128)[:60]
            a,b=call_target_step(LL,P,q,128,300000,randomizer.getrandbits(48))
            p=apply(LL,a)&apply(LL,b)
            GG.append((a,b,p));LL.append(p)
        hit=fit(GG,links,tail,r)
        if hit:
            hit['trial']=r
            save.write_text(json.dumps(hit));return
    raise AssertionError('no S2 fit')
if __name__=='__main__':run(int(os.getenv('N_LINK','4')))
