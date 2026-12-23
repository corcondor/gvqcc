from faster import *
import ctypes as c
def block(vals):return b''.join(x.to_bytes(32,'little')for x in vals)
df=block([0]+diffs)
fix=block(fix14_136+[to_rows(cube,n_f8+n_s4)])
dat=block([to_rows(x,n_f8+n_s4)for x in data30])
d4=block([sum(((((data30[j]>>r[l])^(data30[j]>>r[0])^(M_f8[0]>>(7*j+l-1)))&1)<<(7*j+l-1))for j in range(30)for l in (1,2,3)) for r in rows[n_f8:n_f8+n_s4]])
lib=c.CDLL(str(SCR/'s4pref.so'))
def tryline(line,n):
    sd,P,pt,G=pools(line); rng=random.Random(sd+131*n)
    X,Y=lift(G)
    if len(intersection(X,Y))<90:return
    cache={}
    for m in range(20):
        rng.shuffle(G)
        X,Y=lift(G)
        I=intersection(X,Y)
        pref=sorted([G[i]for i in I])
        if tuple(pref)in cache:continue
        opts=cache[tuple(pref)]=extend(pref,pt)
        if not opts or rank([s for g in opts for s in g])<8:continue
        keys=list(opts)
        CT=0;hist=Counter();seen=set()
        for sh in range(18000):
            R={};trail=[]
            for a in range(22):
                if len(R)==8:break
                u,v=k=rng.choice(keys)
                if all(red(R,z)[0]for z in (u,v,u^v)):
                    add(R,u);add(R,v);trail.append(rng.choice(opts[k]))
            if len(R)!=8:continue
            key=tuple(sorted(trail))
            if key in seen:continue
            seen.add(key)
            gates=pref+trail
            h=lib.score(df,fix,dat,d4,(c.c_uint*282)(*(b for t in gates for b in t)))
            assert h>=0,h
            hist[h]+=1;CT+=1
            if h==0:
                rng.shuffle(gates)
                gates.sort(key=lambda c:bool(pt2L7(c[1])&8))
                BW=bs([tensor(w,t)for p,q,t in gates for w in(p,q)])
                mod.sd=sd;mod.sh=sh
                D=specialize(gates,BW);assert D
                D.update(P=P,line=line.strip(),serial=n)
                log('solved',n,sd,sh,D['rk_r'],CT,hist)
                verify(D)
                (SCR/f'candidate{BANK}.json').write_text(json.dumps(D))
                return D
            if CT%3000==0:log(sd,n,CT,hist)
        log('end',sd,n,CT,hist)
        if CT>4500:return
if __name__=='__main__':
    for i,line in enumerate(Path(sys.argv[3]).read_text().splitlines()):
        if tryline(line,i):break
