"""Independent graph contraction checks for Part XI. Python standard library."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import prod
import json
import flags
import surfaces
import ten


def graph_list():
    # Interleave top and bottom vertices. Edges are indexed from zero.
    out = {}
    for n in range(3,12):
        edges = [(2*i,2*i+1) for i in range(n)]
        edges += [(2*i+j,2*((i+1)%n)+j) for i,j in product(range(n),range(2))]
        out[f'P{n}'] = edges
    edges = []
    for i in range(3):
        a,b,c = 3*i+1,3*i+2,3*i+3
        edges += [(0,a),(a,b),(a,c),(b,c),(b,3*((i+1)%3)+3)]
    out['H'] = edges
    return out


def direct(edges, K, T):
    """Sweep the graph one vertex at a time, not by transfer powers or triangle traces."""
    n = 2*len(edges)//3
    adj = surfaces.adjacency(n,edges)
    active = []
    frontier = {():1}
    # Table indexed by values on incoming edges from smaller vertices;
    # sum the edge pairing when making the new frontier.
    for v in range(n):
        past = [e for e in active if e[1]==v]
        keep = [e for e in active if e[1]!=v]
        future = [(v,w) for w in sorted(adj[v]) if w>v]
        order = [active.index(e) for e in past+keep]
        nxt = Counter()
        for boundary,wt in frontier.items():
            prior = tuple(boundary[j] for j in order)
            for abc,coeff in T.items():
                if not coeff:
                    continue
                z = wt*coeff*prod(K[u][w] for u,w in zip(prior[:len(past)],abc))
                if z:
                    nxt[prior[len(past):]+abc[len(past):]] += z
        active,frontier = keep+future,nxt
    assert not active
    return frontier.get((),0)


def force_gadget(copies, enforce=True):
    # Free/free matches allow ANY pair of target outer vertices of the same bit.
    triples = [(0,0,0),(0,1,1),(1,0,1),(1,1,0)]
    adj = [[4+2*i+b for i,b in enumerate(t)] for t in triples]
    adj += [[j for j in range(4) if v in adj[j]] + [None] for v in range(4,10)]
    order = [0,4,1,6,2,9,3,8,5,7]
    choices = [(j,a,P) for j in range(copies) for a,N in enumerate(adj) for P in permutations(N)]
    by_arc = {}
    for i, u in product(range(3), choices):
        j,a,P = u
        k = (i,j,a,P[i]) if P[i] is not None else (i,(a%2 if enforce else 0))
        by_arc.setdefault(k,set()).add(u)
    visits, assigned = Counter(), {}
    def dfs(r,marked):
        if r==10:
            visits[marked] += 1
            return
        b,allowed = order[r],None
        for i,a in enumerate(adj[b]):
            if a not in assigned:
                continue
            j,x,P = assigned[a]
            y = P[adj[a].index(b)]
            if y is None:
                k = (i,(x%2 if enforce else 0))
                marked += 1
            else:
                k = (i,j,y,x)
            tmp = by_arc.get(k,set())
            allowed = tmp if allowed is None else allowed&tmp
        for u in (allowed if allowed is not None else choices):
            assigned[b] = u
            dfs(r+1,marked)
            del assigned[b]
    dfs(0,0)
    return dict(sorted(visits.items()))


def positive_limit(metric_sign):
    # Direct interpolation in t^2 after extracting the three factors t from wedges.
    xs = [-3,1,2]
    pairs = list(combinations(xs,2))
    even = ((0,0,0),(0,1,1),(1,0,1),(1,1,0))
    def f(x,y,z,w):
        return sum(prod(1+metric_sign*w*u*v for v in (x,y,z)) for u in xs)
    def val(w):
        fs = {(x,y,z):f(x,y,z,w) for x,y,z in product(xs,repeat=3)}
        def L(p,e):
            return prod(fs[tuple(p[i][t[i]^e] for i in range(3))] for t in even)
        return sum((L(p,1)-L(p,0))*prod(a-b for a,b in p) for p in product(pairs,repeat=3))
    vs = [val(w) for w in range(13)]
    coef = [Q(0)]*13
    for i,v in enumerate(vs):
        tmp = [Q(v)]
        for j in range(13):
            if j != i:
                tmp = [(a-j*b)/(i-j) for a,b in zip([Q(0)]+tmp,tmp+[Q(0)])]
        coef = [a+b for a,b in zip(tmp,coef)]
    assert coef[:4] == [0,0,0,-len(xs)**6*metric_sign**3*sum(x*x for x in xs)**3*sum(x**3 for x in xs)]
    return [int(x) for x in coef[:4]]


def run():
    graphs = graph_list()
    for edges in graphs.values():
        surfaces.check_polyhedral_connectivity(surfaces.adjacency(len(edges)*2//3,edges))
    data = {}
    for name,spec in ten.CASES.items():
        row = ten.test(spec)
        K,T = ten.prepare(spec)
        # Direct evaluation for the three tensor-only samples and two CFI inputs.
        for key, edges in graphs.items():
            assert str(direct(edges,K,T)) == row['normalized'][key]
        if name=='real':
            assert Q(row['normalized']['P4']) >= (sum(v*v for v in T.values())/3)**4
        data[name] = row
    assert data['null']['all_zero']
    assert data['prism-blind']['first_witness']=='H' and data['prism-blind']['normalized']['H']=='2'
    assert all((int(v)==0)==(int(g[1:])%2==1) for g,v in data['potts3']['normalized'].items() if g!='H')
    # A singular interaction with an extra unused state must give the same values.
    s = ten.CASES['indefinite']
    assert ten.test(dict(A=[r+[0] for r in s['A']]+[[0]*4],h=s['h']+[7]))==data['indefinite']
    assert ten.test({'A':[[5]]})['all_zero']
    span = [flags.sweep(*ten.prepare(ten.CASES['prism-blind']),n) for n in (2,3)]
    assert span[0]['passes'] and not span[1]['passes']
    visits = [force_gadget(n) for n in (1,2,3)]
    assert visits == [{0:24},{0:48},{0:72}]
    control = force_gadget(1, False)
    assert sum(control.values())-control[0] == 2304
    return dict(cases=data, width=span, surfaces=surfaces.check(), assignments_by_mark_count=visits,
                without_bit_constraint=control,
                degrees_3_5_7_9={str(q):positive_limit(q) for q in (-1,1)})


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Do not disable assertions')
    print(json.dumps(run(),indent=2))
