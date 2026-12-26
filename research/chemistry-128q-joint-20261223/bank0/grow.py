from core import *
M144=(1<<144)-1
a,b=48,6860
U15=fix14_144+[apply(fix14_144,a)&apply(fix14_144,b)]
G15=fix14_199+[apply(fix14_199,a)&apply(fix14_199,b)]
B=bs(U15)
def decompose(targets,k):
    lines=[f'{len(V)} {len(targets)} {k}']+[f'{v:x}' for v in enc]+[f'{v:x}'for v in targets]
    r=subprocess.run([SCR/'decomp'],input=('\n'.join(lines)+'\n').encode(),capture_output=True)
    if r.returncode==1:return None
    r.check_returncode()
    it,*zz=map(int,r.stdout.split())
    z=[i-1 for i in zz if i]
    assert XX(enc[i] for i in z)==targets[it]
    return it,z
def full(B,v):
    for i in sorted(B,reverse=True):
        if v>>i&1:v^=B[i][0]
    return v
def init():
    A=simple(U15,G15)
    vals={full(B,v&M144):(s,t) for v,(s,t) in A.items()}
    vals.pop(0,None)
    D={};V=list(vals);rng.shuffle(V)
    W=[]
    for x in V:
        if add(D,x,1<<len(D))[0]:W.append(x)
    enc=[red(D,x)[1]for x in V]
    T=bs(U15+W);cols=[v for z in zip(hu_144,hv_144) for v in z]
    n=len(T);log('basic',n,len(V))
    B2={};ev=[]
    for c in cols:
        r=full(T,c)
        r0,m0=add(B2,r,1<<len(B2))
        ev.append((1<<(len(B2)-1))if r0 else m0)
    log('residue',len(B2))
    k=(len(B2)+7)//2
    content=f'18 {k} 31\n'+''.join(f'{u&((1<<64)-1)} {u>>64}\n'for u in ev)
    out=subprocess.check_output([SCR/'three'],input=content.encode()).decode()
    return [V,enc,vals,W,[list(map(int,row.split())) for row in out.splitlines()]]
def blocks(first):
    T=bs(U15+W)
    first=list(first)
    first+=rng.sample(sorted(set(range(94))-set(first)),31-len(first))
    F=[v for g in first for v in (hu_144[g],hv_144[g])]
    deps=null([full(T,c)for c in F])
    qs=[red(T,apply(F,t))[1]>>15 for t in deps]
    if rank(qs)!=3:return
    choice=[]; qs=[apply(qs,i) for i in range(1,8)]
    for step in range(3):
        sub=[0]
        for i in choice:sub+=[t^enc[i] for t in sub]
        Q=[x^y for x in qs if red(bs(sub),x)[0]for y in sub]
        rng.shuffle(Q)
        R=decompose(Q[:45],3)
        if not R and len(choice)<=step*3:R=decompose(Q[:3],4)
        if not R:return
        choice+=R[1]
    C=[(a,b)]+[vals[V[i]]for i in choice]
    U=fix14_144.copy()
    for m,n in C:U.append(apply(U,m)&apply(U,n))
    if rank(U+E1_144)!=len(U)+30 or rank(U+F)!=len(U)+59:return
    log('triple',len(C),rank(U+F))
    return C,first
def build():
    for trial in range(100):
        log('building',trial)
        U=list(fix14_144);G=[]
        def extend(a,b):
            p=apply(U,a)&apply(U,b)
            assert rank(U+E1_144+[p])==len(U)+31
            U.append(p);G.append((a,b,p))
        temp=blocks(sets[trial%len(sets)])
        if not temp:continue
        forced,first=temp
        for aa,bb in forced:extend(aa,bb)
        while len(U)<25:
            extend(*call_target_step(U,orth(H_144,144),orth(U+E1_144,144)[:60],144,500000,rng.getrandbits(48)))
        F=[v for g in first for v in (hu_144[g],hv_144[g])]
        while rank(U+F)<87:
            P=orth(U+F,144)
            res=call_target_step(U,P+[0]*(64-len(P))+orth(H_144,144),orth(U+E1_144,144)[:60],144,29000000,rng.getrandbits(48),True)
            if res is None:break
            aa,bb,c,d=res
            extend(aa,bb);extend(c,d)
            log('pair',len(U),rank(U+F))
        if rank(U+F)!=87:continue
        P=orth(U+F,144)
        while len(U)<70:
            d=len(U)
            res=call_target_step(U,P,orth(U+E1_144,144)[:60],144,max(1000000,1<<max(0,59-d)),rng.getrandbits(48))
            if not res:log("miss",d);break
            extend(*res)
            if d<38 or d%10==9:log("growth",len(U))
        if len(U)==70:return U,G,first
    raise ValueError('growth')
ck=cache/'grow.json'
if not ck.exists():
    src=cache/'good.json'
    if not src.exists():src.write_text(json.dumps(init()))
    V,enc,vals,W,sets=json.loads(src.read_text())
    vals={int(x):y for x,y in vals.items()}
    V=V[:50000];enc=enc[:50000]
    ck.write_text(json.dumps([build(),gates,x_s4]))
