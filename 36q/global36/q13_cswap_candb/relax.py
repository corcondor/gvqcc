exec(open('perm.py').read().split("c1=normL(C1)")[0])
start=(I,I,I)
C1X={c:(C1[c][0],C1[c][1]) for c in range(4)}
def matchX(st,CX):
    R=(I,)+st
    for which in (0,1):
        lam=CX[0][which]
        for c in (1,2,3):
            if vrow(lam,R[c])!=CX[c][which]: return False
    return True
dS=bfs(start,2)
hits=[ (d,s) for s,d in dS.items() if matchX(s,C1X)]
print('relaxed C1 (X,Y only) within 2 of start:',collections.Counter(d for d,s in hits))
# for each hit, can U,V be case-independent? need 2 vectors mu with vrow(mu,R_c)=mu for all c, independent of lam's
for d,s in hits[:50]:
    R=(I,)+s
    fixed=[m for m in range(1,16) if all(vrow(m,R[c])==m for c in (1,2,3))]
    print(d,'fixed vectors:',len(fixed))
h2=[d for s,d in dS.items() if matchX(s,C2X)]
print('C2 (X,Y only) within 2 of start:',collections.Counter(h2))
