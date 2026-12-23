from turn import *
s=json.loads(Path(os.getenv("FROM",cache/"new.json")).read_text());s["n_tail_keep"]=41
C=fix14_211+s['vchain']+[p1_211]
B=bs(C)
Q=[v&w for i,v in enumerate(C)for w in C[:i] if add(B,v&w)[0]]
HH=s['H_199'][:128]+[p2_211,p3_211]
HH0=bs(HH);add(HH0,p1_211,0)
ker=null([red(HH0,v)[0]for v in Q])
Dq=[apply(Q,m)for m in ker]
GB=[red(HH0,v)[1]for v in Dq]
tail=s['tail']
print('Q, ker, tail',len(Q),len(ker),len(tail))
for c in [[],tail,rem_gates]:
    cols=fix17_g+[v for g in c for v in (um_g[g],vm_g[g])]
    print(rank(cols),rank(cols+GB),len(GB)+rank(cols)-rank(cols+GB))
t=set(tail)
# A sixth phase relation is chosen only after all 227 fibers have been lifted.
def choose(t):
    head=fix17_g+[v for g in t for v in (um_g[g],vm_g[g])]
    Z=[g for g in rem_gates if g not in t]
    best=(100,None)
    choices=[]
    for i in range(128):
        rng.shuffle(Z)
        A=head+[v for g in Z for v in (um_g[g],vm_g[g])]
        V=null(A+GB)
        j=0
        for idx in range(len(head),len(A)):
            for h in range(j,len(V)):
                if V[h]>>idx&1:
                    V[j],V[h]=V[h],V[j]
                    for x in range(len(V)):
                        if x!=j and V[x]>>idx&1:V[x]^=V[j]
                    j+=1;break
        for m,v in enumerate(V):
            for y in [0]+V[:m]:
                a=v^y
                if not a>>len(A):continue
                mask=(a&((1<<len(A))-1))>>len(head)
                supp={Z[j//2] for j in ids(mask)}
                if len(supp)<best[0]:best=len(supp),supp
                if len(t)+len(supp)<=41:choices.append(t|supp)
        if len(choices)>12:break
    log('supp',best[0],best[1])
    return choices
def attempt(t):
    options=choose(t)
    F=fix14_1219+[addresses[10]]+addresses[4:7]
    w=[a|(b<<1219)for i,(a,b)in enumerate(zip(wk,wp)) if i%7<6]
    H=[lift(x)for x in HH]
    x,y,z=addresses[4],addresses[5]^H[128],addresses[6]^H[129]
    H.extend([x,y,z,x&y,x&z,y&z,x&y&z])
    assert rank(H)==137
    hist={}
    options=[z for z in options if len(z)<=41]or[t]
    for z in range(24):
        cand=rng.choice(options)if options else t
        pad=list(set(rem_gates)-cand);rng.shuffle(pad)
        seq=list(cand)+pad[:41-len(cand)]
        rng.shuffle(seq)
        V=F+[apply(H,v) for g in seq for v in (um_g[g],vm_g[g])]
        VV=[v|(v<<1219)for v in V]
        try:preparekill(VV[:17]+w+VV[17:],47)
        except AssertionError as e:
            key=str(e).split(' at ')[-1].split('/')[0];hist[key]=hist.get(key,0)+1
            continue
        log('PASS tail',z,hist)
        s['ord_full']=list(range(34))+pad[41-len(cand):]+seq
        f=cache/'ready.json';f.write_text(json.dumps(s))
        return True
    log('failure',hist)
assert attempt(t)
