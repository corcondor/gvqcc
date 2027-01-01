"""Exact low-slack assignment cycles for a fixed matrix of binary64 overlaps."""
from fractions import Fraction
import numpy as np

def graph(A, bound=Fraction(1,1000)):
    # j denotes the column currently matched to row j. All changes use integers.
    n=len(A)
    pairs=[[float(v).as_integer_ratio() for v in row] for row in A]
    unit=max(q for row in pairs for _,q in row)
    weights=[[p*(unit//q) for p,q in row]for row in pairs]
    w=[[row[i]-v for v in row]for i,row in enumerate(weights)]
    d=np.array(w,dtype=object)
    for k in range(n):
        d=np.minimum(d,d[:,k,None]+d[k,None,:])
    if np.any(np.diag(d)<0): raise ValueError('Nonoptimal assignment')
    limit=int(bound*unit)
    adj=[[j for j in range(n) if i!=j and w[i][j]+d[j,i]<=limit]for i in range(n)]
    low=[]
    def walk(t,g):
        a,b=t[0],t[-1]
        for j in adj[b]:
            h=g+w[b][j]
            if h+d[j,a]>limit:continue
            if j==a:
                rect=[w[i][v]-w[a][v]+w[a][i] for i,v in zip(t,t[1:]+t[:1])]
                assert sum(rect)==h
                low.append((t,h,rect))
            elif j>a and j not in t:walk(t+[j],h)
    for i in range(n):walk([i],0)
    low.sort(key=lambda x:(len(x[0]),x[0]))
    return unit,adj,low

def constraints(U,p):
    A=abs(U)[:,p]
    unit,adj,low=graph(A)
    # Also keep the previous local summation order (predecessors rather than successors).
    result=[]
    for t,h,_ in low:
        I=np.array(t[:1]+t[:0:-1])
        a=p[I]
        b=np.roll(a,1)
        result.append((I,a,b,(abs(U[I,a])-abs(U[I,b])).sum()))
    return result
