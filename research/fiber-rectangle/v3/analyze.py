"""Small signed-graph noise/compression calculator; Python >= 3.10, stdlib only.

python3 analyze.py k4 --flip 1/4 --budget 2
python3 analyze.py k33 --flip 1/10 --budget 2
python3 analyze.py graph.json --flip 1/8 --budget 3   # {"n":..., "edges":[[0,1],...]}

Assumptions: uniform independent true signs, independent flips on the ORIGINAL
edges. Target: normalized signed cycle sums at every present length. Equal
observed feature vectors can be assigned a common class without increasing risk.
"""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path


def graph(name):
    if name == 'k4':
        return 4, list(combinations(range(4), 2))
    if name == 'k33':
        return 6, [(i, j) for i in range(3) for j in range(3, 6)]
    data = json.loads(Path(name).read_text())
    return data['n'], data['edges']


def coordinates(n, edges):
    if not isinstance(n, int) or not 1 <= n <= 12:
        raise ValueError('n must be between 1 and 12')
    edges = [tuple(sorted(pair)) for pair in edges]
    if len(set(edges)) != len(edges) or not all(isinstance(a, int) and isinstance(b, int)
                                                and 0 <= a < b < n for a, b in edges):
        raise ValueError('distinct undirected edges, vertices 0,...,n-1 required')
    adj = [[] for _ in range(n)]
    root = list(range(n))
    chords = []
    for a, b in edges:
        if root[a] == root[b]:
            bit = 1 << len(chords)
            chords.append((a, b))
        else:
            bit = 0
            root = [root[a] if x == root[b] else x for x in root]
        adj[a].append((b, bit))
        adj[b].append((a, bit))
    if len(chords) > 14:
        raise ValueError('small graphs only: at most 14 non-tree edges')
    cycles = defaultdict(list)

    def visit(path, mask):
        for v, bit in adj[path[-1]]:
            if v == path[0] and len(path) >= 3 and path[1] < path[-1]:
                cycles[len(path)].append(mask ^ bit)
            elif v > path[0] and v not in path:
                visit(path+[v], mask ^ bit)
    for start in range(n):
        visit([start], 0)
    return chords, dict(sorted(cycles.items()))


def profiles(chords, cycles):
    # Walsh transform of each cycle-mask indicator. No assumption that the
    # observational errors of the derived chord coordinates are independent.
    columns = []
    for masks in cycles.values():
        a = [0]*(1 << len(chords))
        for mask in masks:
            a[mask] += 1
        h = 1
        while h < len(a):
            for start in range(0, len(a), 2*h):
                for i in range(start, start+h):
                    a[i], a[i+h] = a[i]+a[i+h], a[i]-a[i+h]
            h *= 2
        columns.append(a)
    return Counter(zip(*columns)) if columns else Counter({(): 1})


def optimum(rows, counts, theta, budget):
    """Exact weighted partition DP. Maximize retained squared norm."""
    points = sorted(rows)
    size = len(points)
    if size > 12:
        raise ValueError(f'{size} distinct profiles; this exact demo supports at most 12')
    scales = [theta**(2*j)/m for j, m in counts.items()]
    samples = sum(rows.values())

    @lru_cache(None)
    def gain(mask):
        selected = [i for i in range(size) if mask >> i & 1]
        mass = sum(rows[points[i]] for i in selected)
        sums = [sum(rows[points[i]]*points[i][h] for i in selected) for h in range(len(scales))]
        return sum((s*v*v for s, v in zip(scales, sums)), Q(0))/(samples*mass)

    @lru_cache(None)
    def solve(mask, k):
        if k == 1:
            return gain(mask), (mask,)
        first = mask & -mask
        rest = mask ^ first
        sub = rest
        best = None
        while True:
            group = first | sub
            rem = mask ^ group
            if rem.bit_count() >= k-1:
                g, tail = solve(rem, k-1)
                choice = (gain(group)+g, (group,)+tail)
                if best is None or choice[0] > best[0]:
                    best = choice
            if not sub:
                return best
            sub = (sub-1) & rest
    retained, masks = solve((1 << size)-1, min(budget, size))
    out = []
    for mask in masks:
        part = [x for i, x in enumerate(points) if (mask >> i) & 1]
        mass = sum(rows[x] for x in part)
        estimates = [theta**j * Q(sum(rows[x]*x[h] for x in part), mass)
                     for h, j in enumerate(counts)]
        out.append({'observed_sums': part, 'multiplicity': mass,
                    'estimated_clean_sums': list(map(str, estimates))})
    return retained, out


def analyze(n, edges, flip, budget):
    flip = Q(flip)
    if not 0 <= flip <= Q(1, 2) or not isinstance(budget, int) or budget < 1:
        raise ValueError('0 <= flip <= 1/2 and positive integer budget required')
    chords, cycles = coordinates(n, edges)
    rows = profiles(chords, cycles)
    counts = {j: len(masks) for j, masks in cycles.items()}
    theta = 1-2*flip
    available = sum((theta**(2*j) for j in counts), Q(0))
    retained, partition = optimum(rows, counts, theta, budget)
    return {'flip': str(flip), 'budget': budget, 'chords': chords, 'cycle_counts': counts,
            'profiles': len(rows), 'records': partition, 'noise_loss': str(len(counts)-available),
            'compression_loss': str(available-retained), 'total_loss': str(len(counts)-retained)}


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('source', help='k4, k33 or a graph JSON file')
    p.add_argument('--flip', type=Q, default=Q(1, 4))
    p.add_argument('--budget', type=int, default=2)
    args = p.parse_args()
    print(json.dumps(analyze(*graph(args.source), args.flip, args.budget), indent=2))
