"""Four-candidate rule in hulls.tex, with exact integer bisection for each parity."""
import json
import sys
from bipartite import point, check


def optimum(n):
    if n < 10**7:
        raise ValueError('This proof guarantees the rule only for n >= 10^7')
    candidates = []
    for eps in (0,1):
        def derivative(k):
            # d/dk of s8 on the continuous extension for this parity.
            return (-4*k*n*n + 12*k*k*n + 4*k**3 + 8*n*n - 8*k*n - 60*k*k
                    -32*n + 104*k - 4*eps*(n+k) + 20*eps)
        lo = (29*n+99)//100
        hi = (315*n)//1000
        lo += (n-lo-eps)%2
        hi -= (n-hi-eps)%2
        check(derivative(lo)<0<derivative(hi))
        while hi-lo>2:
            mid = lo+2*((hi-lo)//4)
            if derivative(mid)<0: lo=mid
            else: hi=mid
        for k in (lo,hi):
            m=n-k
            counts=[0]*8
            counts[0]=(m+1)//2
            counts[3]=m//2
            counts[7]=k
            b4,b6,b8=point(4,counts)
            candidates.append({'k':k,'epsilon':eps,'b8':b8,'counts':counts})
    best=max(x['b8'] for x in candidates)
    return {'n':n,'tested':candidates,'best_k':[x['k'] for x in candidates if x['b8']==best],
            'max_negative_eight_cycles':best,'total_eight_cycles':3*n*(n-1)*(n-2)*(n-3)}


if __name__=='__main__':
    print(json.dumps(optimum(int(sys.argv[1])),indent=2))
