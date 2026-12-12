"""Necessary degree budget for individually settled signs, 4 half-paid units."""
from reach import canonext,explore
from xor_second import trace
from core import *
def run():
    old={canonext(trace(ops)) for ops in json.loads(Path('paths.json').read_text())}
    m=Counter();stats=Counter()
    for i,ops in enumerate(json.loads(Path('xor_second.json').read_text())):
        U=trace(ops)
        Z=canonext(U)
        if Z in old:m['also old']+=1
        result=explore(Z,4,stats)
        if result is None:m['no immediate path']+=1
        else:
            m['degree feasible']+=1
            print(i,[[j,inds(solve(basis(U)[0],x)),a,b]for j,x,a,b in result],flush=True)
    print('counts',m)
    print('states',stats)
if __name__=='__main__':run()
