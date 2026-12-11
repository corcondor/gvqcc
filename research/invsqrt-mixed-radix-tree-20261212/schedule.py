"""Minimize physical loader paid cost at fixed mathematical digit weights.

Hold the last trit fixed at the square transition. Score the 3->2 transition
and every 2->2 XOR difference using the actual ANF loader.
"""
import itertools, math, json, sys
from pathlib import Path
from collections import Counter
from oracle import Gates
from selectors_inv import A
from narrow import load
from sweep import digits

def optimize(rad,rows):
    binary=[w for r,w in digits(rad) if r==2][-3:]
    assert len(binary)==3
    tri=[w for r,w in digits(rad) if r==3]
    before=[sum(((row[1]//w)%2)<<i for i,w in enumerate(binary)) for row in rows]
    values=[[(row[1]//w)%3 for row in rows] for w in tri]
    n=len(values)
    def cost(tbl,opts):
        g=Gates()
        load(g,A,opts,tbl,len(opts)==2)
        op=Counter(s.split()[0] for s in g.rows)
        return op['CCX']+op['CSWAP']
    start=[cost([x^(y<<1) for x,y in zip(before,row)],[31,32,33]) for row in values]
    edges=[[0]*n for _ in range(n)]
    for i,j in itertools.combinations(range(n),2):
        edges[i][j]=edges[j][i]=cost([x^y for x,y in zip(values[i],values[j])],[32,33])
    dp={(1<<i,i):(start[i],[i]) for i in range(n)}
    for mask in range(1,1<<n):
        for last in range(n):
            if (mask,last) not in dp:
                continue
            val,seq=dp[mask,last]
            for j in range(n):
                if not mask>>j&1:
                    dest=(mask|1<<j,j)
                    dp[dest]=min(dp.get(dest,(math.inf,[])),(val+edges[last][j],seq+[j]))
    optimum,seq=dp[(1<<n)-1,n-1]
    return dict(initial=start[0]+sum(edges[i][i+1] for i in range(n-1)),
                optimum=optimum,schedule=seq,weights=tri,start=start,edges=edges)

if __name__=='__main__':
    name=sys.argv[1]
    rows=json.loads(Path('cache/'+name+'.plan.json').read_text())['table']
    rad=json.loads(Path('cache/'+name+'.build.json').read_text())['case'][0]
    ans=optimize(rad,rows)
    print(json.dumps(ans))
    Path('results/'+name+'_schedule.json').write_text(json.dumps(ans,indent=2)+'\n')
