"""Check exact arc pruning, orientation and rectangle sums against all simple cycles."""
from itertools import combinations, permutations
from fractions import Fraction
import numpy as np
from scipy.optimize import linear_sum_assignment
from exchange import graph

def verify():
    rng=np.random.default_rng(710)
    tested=0
    for n in range(2,8):
        for _ in range(8):
            B=rng.integers(0,21,size=(n,n))
            A=B[:,linear_sum_assignment(-B)[1]]
            u,adj,low=graph(A/16,Fraction(3,16))
            expected={}
            for l in range(2,n+1):
                for group in combinations(range(n),l):
                    for rest in permutations(group[1:]):
                        c=(group[0],)+rest
                        cost=sum(int(A[i,i]-A[i,j]) for i,j in zip(c,c[1:]+c[:1]))
                        if cost<=3:expected[c]=Fraction(cost,16)
                        tested+=1
            assert {tuple(c):Fraction(g,u) for c,g,r in low}==expected
            assert {edge for c in expected for edge in zip(c,c[1:]+c[:1])}=={
                (i,j) for i,row in enumerate(adj) for j in row}
    try:graph(np.array([[0.,1.],[1.,0.]]))
    except ValueError:pass
    else:raise AssertionError("Nonoptimal assignment accepted")
    print(tested,'cycles checked')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    verify()
