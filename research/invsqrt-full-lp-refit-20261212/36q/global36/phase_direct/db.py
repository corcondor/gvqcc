# 4線上の3ゲート以内の列を、働き（置換＋符号）ごとにまとめた表
import itertools, pickle
W=4
gates=[]
for a in range(W): gates.append(('X',(a,)))
for a in range(W): gates.append(('Z',(a,)))
for a,b in itertools.permutations(range(W),2): gates.append(('CX',(a,b)))
for a,b in itertools.combinations(range(W),2): gates+= [('SWAP',(a,b)),('CZ',(a,b))]
for (a,b),t in itertools.product(itertools.combinations(range(W),2),range(W)):
    if t not in (a,b): gates.append(('CCX',(a,b,t)))
for c in range(W):
    for a,b in itertools.combinations([x for x in range(W) if x!=c],2): gates.append(('CSWAP',(c,a,b)))
for a,b,c in itertools.combinations(range(W),3): gates.append(('CCZ',(a,b,c)))
print(len(gates))
def act(g,s):
    op,q=g; b=[(s>>i)&1 for i in range(W)]; sg=1
    if op=='X': b[q[0]]^=1
    elif op=='CX': b[q[1]]^=b[q[0]]
    elif op=='CCX': b[q[2]]^=b[q[0]]&b[q[1]]
    elif op=='SWAP': b[q[0]],b[q[1]]=b[q[1]],b[q[0]]
    elif op=='CSWAP':
        if b[q[0]]: b[q[1]],b[q[2]]=b[q[2]],b[q[1]]
    else:
        if all(b[x] for x in q): sg=-1
    return sum(v<<i for i,v in enumerate(b)),sg
T={}
for k,g in enumerate(gates):
    T[k]=[act(g,s) for s in range(16)]
def sig(seq):
    perm=list(range(16)); sgn=[1]*16
    for k in seq:
        t=T[k]
        for s in range(16):
            ns,sg=t[perm[s]]; perm[s]=ns; sgn[s]*=sg
    return (tuple(perm),tuple(sgn))
COST={'CCX':1,'CSWAP':1,'CCZ':1}
DB={}
for L in range(0,4):
    for seq in itertools.product(range(len(gates)),repeat=L):
        s=sig(seq); c=sum(COST.get(gates[k][0],0) for k in seq)
        e=DB.setdefault(s,[])
        if len(e)<60: e.append((c,seq))
print('classes',len(DB))
pickle.dump((gates,DB),open('db4.pkl','wb'))
