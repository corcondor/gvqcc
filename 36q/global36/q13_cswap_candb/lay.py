import sys,random,numpy as np,itertools; sys.path.insert(0,'/home/claude/deg'); sys.path.insert(0,'/home/claude/q23')
import av,fsim
K=fsim.load('/home/claude/q23/candb.kmb'); ops=K[-1]
rng=np.random.default_rng(5); xs=np.sort(rng.choice(np.arange(1,fsim.N+1),20000,replace=False)).astype(np.uint32)
NS=len(xs);ONES=(1<<NS)-1;R=random.Random(1)
pk=lambda a:int.from_bytes(np.packbits(a.astype(np.uint8),bitorder='little'),'little')
q=[pk((xs>>j)&1) for j in range(22)]+[0]*14
b={};st=[ONES]
A=[25,0,2,10,8,9];Bq=[31,3,11,33,26,7];hA=[22,4,6,12,23,21];hB=[32,19,5,20,30,27]
CH=[7472,7800,7842,8446,8513]
orig=None
def report(i):
    s=orig['s'];t=orig['t']
    print('== at',i)
    for k in range(6):
        lane={'A':orig[A[k]],'B':orig[Bq[k]],'hA':orig[hA[k]],'hB':orig[hB[k]]}
        names=list(lane)
        row=[]
        for pos,P in [('A',A[k]),('B',Bq[k]),('hA',hA[k]),('hB',hB[k])]:
            cases=[]
            for sv in (0,1):
                for tv in (0,1):
                    m=(s if sv else ONES^s)&(t if tv else ONES^t)
                    got='?'
                    for r in range(1,5):
                        for comb in itertools.combinations(names,r):
                            for cst in (0,ONES):
                                val=cst
                                for c in comb: val^=lane[c]
                                if (val^q[P])&m==0: got=('~' if cst else '')+'+'.join(comb); break
                            if got!='?': break
                        if got!='?': break
                    if got=='?' and q[P]&m==0: got='0'
                    cases.append(got)
            row.append(f'{pos}:{"/".join(cases)}')
        print(k,'  '.join(row))
for i,(v,w,m,c) in enumerate(ops):
    if i>8513: break
    if i==7440: orig={j:q[j] for j in range(36)}; orig['s']=q[17]^ONES; orig['t']=q[13]
    if i in CH: report(i)
    v&=127;co=st[-1]
    if c is not None:
        bb=b.get(c&0x7fffffff,0); co&=(ONES^bb) if c>>31 else bb
    if v==1:
        if c is None: st.pop()
        else: st.append(co)
        continue
    if v==80:
        r=R.getrandbits(NS); b[m]=(b.get(m,0)&~co)|(r&co); q[w[0]]&=~co
    elif v==66: b[m]=b.get(m,0)^co
    elif v in(64,65): b[m]=(b.get(m,0)&~co)|(co if v==65 else 0)
    elif v==17: q[w[0]]^=co
    elif v==33: q[w[1]]^=q[w[0]]&co
    elif v==49: q[w[2]]^=q[w[0]]&q[w[1]]&co
    elif v==34: x,y=w; t_=(q[x]^q[y])&co; q[x]^=t_; q[y]^=t_
    elif v==50: k_,x,y=w; t_=(q[x]^q[y])&q[k_]&co; q[x]^=t_; q[y]^=t_
