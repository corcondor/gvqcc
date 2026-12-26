"""Exact boundary movies for sewing.tex. Uppercase denotes the paired letter.
The code letter p denotes q in the paper. Only Python's standard library is used.
"""
from collections import Counter, defaultdict
from itertools import permutations, product
from fractions import Fraction
import json

ALPHABET = 'pPxXyYuUvV'
TRIPLES = tuple(sorted({''.join(t) for w in ('pxY','XXX','yyy','PuV','UUU','vvv')
                        for t in permutations(w)}))
C = ((0,0),(2,2),(1,1),'R',(2,1),(2,1))
D = ((1,1),(1,1),(2,0),(1,1),'R',(3,1))
OUTPUTS = defaultdict(list)
for t in TRIPLES:
    for j in range(4):
        OUTPUTS[t[:j].swapcase()].append(t[j:])


def words(n):
    return map(''.join,product(ALPHABET, repeat=n))


def act(w,op):
    if op == 'R':
        yield w[1:]+w[:1]
    else:
        j,s = op
        assert 0 <= s <= s+j <= len(w)
        for z in OUTPUTS[w[s:s+j]]:
            yield w[:s]+z+w[s+j:]


def run(w,ops):
    counts = Counter({w:1})
    for op in ops:
        new = Counter()
        for a,n in counts.items():
            for b in act(a,op):
                new[b] += n
        counts = new
    return counts


def matrix(n,ops):
    return {w: dict(image) for w in words(n) if (image:=run(w,ops))}


def transitions(w,N,cyclic):
    n = len(w)
    if cyclic and n >= 2:
        yield w[1:]+w[:1],False
    if n+2 <= N:
        for i in range(n+1):
            for c in ALPHABET:
                yield w[:i]+c+c.swapcase()+w[i:],False
    for i in range(n-1):
        if w[i] == w[i+1].swapcase():
            yield w[:i]+w[i+2:],False
    for j in range(4):
        if n+3-2*j <= N:
            for i in range(n-j+1):
                for v in act(w,(j,i)):
                    yield v, True


def components(N,cyclic):
    # Kosaraju, using explicit stacks. A trace survives iff there is a
    # marked edge in an SCC: all coefficients in this basis are nonnegative.
    adj, rev, marked = {}, defaultdict(list), []
    for n in range(N+1):
        for u in words(n):
            adj[u] = []
            for v,b in transitions(u,N,cyclic):
                adj[u].append(v)
                rev[v].append(u)
                if b:
                    marked.append((u,v))
    done, finish = set(), []
    for root in adj:
        if root in done:
            continue
        stack = [(root,False)]
        while stack:
            x,exit_now = stack.pop()
            if exit_now:
                finish.append(x)
            elif x not in done:
                done.add(x)
                stack.append((x,True))
                stack.extend((y,False) for y in adj[x] if y not in done)
    labels = {}
    for x in reversed(finish):
        if x in labels:
            continue
        labels[x] = x
        stack = [x]
        while stack:
            y = stack.pop()
            for z in rev[y]:
                if z not in labels:
                    labels[z] = x
                    stack.append(z)
    visible = {labels[u] for u,v in marked if labels[u]==labels[v]}
    sizes = Counter(labels.values())
    return dict(width=N, cyclic=cyclic, words=len(adj),
                visible_component_sizes=sorted(sizes[x] for x in visible),
                visible_single_letters=[u for u in ALPHABET if labels[u] in visible])


def ribbon(ops):
    # Every wire carries an edge ID from its birth until its consumption.
    # Close the last wire to ID 0.  Cyclic lists are input order followed by
    # reverse output order. No summation or assumed graph topology here.
    live, born, order = [0], 1, []
    for op in ops:
        if op=='R':
            live = live[1:]+live[:1]
        else:
            j,s = op
            old = live[s:s+j]
            new = list(range(born,born+3-j))
            born += 3-j
            order.append(old+new[::-1])
            live[s:s+j] = new
    assert len(live)==1
    order = [[e if e!=live[0] else 0 for e in row] for row in order]
    ends = defaultdict(list)
    for i,row in enumerate(order):
        for e in row:
            ends[e].append(i)
    assert all(len(v)==2 and v[0]!=v[1] for v in ends.values())
    succ = {}
    for i,row in enumerate(order):
        for j,e in enumerate(row):
            v = sum(ends[e])-i
            succ[v,e] = (i,row[(j+1)%3])
    faces = []
    while succ:
        start = edge = next(iter(succ))
        face = []
        while edge in succ:
            face.append(edge[0]); edge = succ.pop(edge)
        assert edge==start
        faces.append(face)
    n,m = len(order),len(ends)
    g2 = 2-n+m-len(faces)
    assert not g2%2
    rename = {e:i for i,e in enumerate(sorted(ends))}
    order = [[rename[e] for e in row] for row in order]
    return dict(edges=[ends[e] for e in sorted(ends)],rotation=order,
                faces=faces,genus=g2//2)


def check():
    assert len(TRIPLES)==16
    assert matrix(1,C)=={'p':{'PP':2},'P':{'pp':2}}
    assert matrix(2,D)=={'pp':{'P':2},'PP':{'p':2}}
    assert not matrix(1,[x for x in C if x!='R'])
    assert not matrix(2,[x for x in D if x!='R'])
    traces, genera = [], []
    for i,j in product(range(2), repeat=2):
        events = tuple(t for t in C if i or t!='R')+tuple(t for t in D if j or t!='R')
        m = matrix(1,events)
        assert m == ({'p':{'p':4},'P':{'P':4}} if i and j else {})
        genera.append(ribbon(events)["genus"])
        traces.append(sum(m[x].get(x,0) for x in m))
    assert genera == [0,1,1,1]
    torus = ribbon(C+D)
    assert torus['genus']==1 and len(set(map(tuple,torus['edges'])))==15
    rows = [components(3,True),components(4,False),components(4,True)]
    assert [r['visible_component_sizes'] for r in rows]==[[],[],[214]*8+[309]*2]
    assert rows[-1]['visible_single_letters']==['p','P']
    # Basis weights give Cardy left and right side on each primitive sector.
    mult = (2,8)
    amplitudes = [{str(m):str(Fraction(m)**(2-2*h)) for m in mult} for h in range(4)]
    return dict(C=matrix(1,C),D=matrix(2,D),return_map=matrix(1,C+D),
                switch_traces=traces,switch_genera=genera,torus=torus,width_tests=rows,
                identity_projection_gram=[[10,2],[2,2]],closed_amplitudes_by_genus=amplitudes)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Do not disable assertions')
    print(json.dumps(check(),indent=2))
