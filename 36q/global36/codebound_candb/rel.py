import sys
f=open(sys.argv[1]);P,NW=map(int,f.readline().split())
names=sys.argv[2].split(',')
A=[list(map(int,f.readline().split())) for _ in range(P)];B=[list(map(int,f.readline().split())) for _ in range(P)]
ONE=(1<<64)-1
def reduce(vecs):
    # vecs: list of (sig, label-mask); return basis dict pivot->(sig,mask)
    basis=[]
    for s,m in vecs:
        for bs,bm in basis:
            if s^bs < s: s^=bs; m^=bm
        if s: basis.append((s,m)); basis.sort(key=lambda t:-t[0])
        else: yield ('rel',m)
    yield ('basis',basis)
for p in range(P):
    vecs=[(A[p][i],1<<i) for i in range(NW)]+[(ONE,1<<NW)]
    rels=[];basis=None
    for t in reduce(vecs):
        if t[0]=='rel': rels.append(t[1])
        else: basis=t[1]
    def nm(m): return '+'.join([names[i] for i in range(NW) if m>>i&1]+(['1'] if m>>NW&1 else []))
    outs=[]
    for j in range(NW):
        s=B[p][j];m=0
        for bs,bm in basis:
            if s^bs<s: s^=bs;m^=bm
        outs.append(nm(m) if s==0 else '??')
    print(f'p{p} rank{len(basis)} rels[{", ".join(nm(r) for r in rels)}]')
    print('    ', ' '.join(f'{names[j]}<-{outs[j]}' for j in range(NW)))
