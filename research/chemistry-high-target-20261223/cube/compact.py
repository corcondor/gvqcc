"""Synthesize two independent products for each extra direction on the 33+1/2 cut."""
from f65 import *
def build():
    rng.seed(SEED_START*401+2023*BANK)
    F=first_vecs_136
    recent=None
    for trial in range(80):
        log("building",trial)
        U,G,V,M,L=json.loads((cache/"chain.json").read_text())
        if recent:U,G=map(list,recent)
        def extend(a,b):
            p=apply(U,a)&apply(U,b)
            assert rank(U+E1_136+[p])==len(U)+31
            assert ext136(p&M132)==p
            U.append(p);G.append((a,b,p))
        while rank(U+F)<84:
            extend(*call_target_step(U,P_H136,orth(U+E1_136,134)[:60],134,500000,rng.getrandbits(48)))
        while rank(U+F)<88:
            P=orth(U+F,134)
            res=call_target_step(U,P+[0]*(64-len(P))+P_H136,orth(U+E1_136,134)[:60],134,18000000,rng.getrandbits(48),True)
            if res is None:break
            a,b,c,d=res
            extend(a,b);extend(c,d)
            if len(U)==23:
                recent=U[:],G[:]
                if not trial:rng.seed(707070+BANK)
            log('pair',len(U),rank(U+F))
        if rank(U+F)!=88:continue
        P=orth(U+F,134)
        while len(U)<62:
            d=len(U)
            res=call_target_step(U,P,orth(U+E1_136,134)[:60],134,max(300000,1<<max(0,51-d)),rng.getrandbits(48))
            if not res:
                for rp in range(3 if d>=26 else 0):
                    res=call_target_step(U,P,orth(U+E1_136,134)[:60],134,max(300000,1<<max(0,51-d)),rng.getrandbits(48))
                    if res:break
                if not res:log("miss",d);break
            extend(*res)
            if d<31 or d%10==9:log("growth",len(U))
        if len(U)==62:return U,G,P
    raise ValueError('growth')
ck=cache/'pair.json'
if not ck.exists():ck.write_text(json.dumps(build()))
U,G,P=json.loads(ck.read_text())
