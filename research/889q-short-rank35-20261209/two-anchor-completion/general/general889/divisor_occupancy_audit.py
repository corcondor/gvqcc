#!/usr/bin/env python3
"""Exact occupancy diagnostic for divisor-folded joint recurrence.
NOT a quantum decoder, KMB, or official validation result.
Uses the official benchmark weight distribution, not evaluator seeds.
"""
import json
import math
from fractions import Fraction
from pathlib import Path
import numpy as np

M, N, W, Q, R = 4095, 70, 35, 4096, 2016
k = np.arange(W+1, dtype=np.float64)
off = np.sqrt(k[1:] * (M-k[1:]+1))
_, v = np.linalg.eigh(np.diag(k*(Q-2*R)/math.sqrt(R*(Q-R)))+
                       np.diag(off, 1)+np.diag(off, -1))
p = np.abs(v[:, -1])**2
p /= p.sum()
rows = []
for d in range(2, M+1):
    if M % d:
        continue
    B = M//d
    cap = N//(d+1)
    counts, denom, conditional = {0: 1}, 1, []
    for w in range(W+1):
        assert sum(counts.values()) == denom
        conditional.append(float(Fraction(
            sum(v for j,v in counts.items() if j <= cap), denom)))
        if w == W:
            break
        new = {}
        for j,v in counts.items():
            if j*d > w:
                new[j] = new.get(j, 0)+v*(j*d-w)
            if j < B:
                new[j+1] = new.get(j+1, 0)+v*(M-j*d)
        counts = new
        denom *= M-w
    rows.append(dict(divisor=d, fibers=B, degree_capacity=cap,
                     probability=float(p @ conditional),
                     weight31=conditional[31], weight35=conditional[35]))
rows.sort(key=lambda r: -r["probability"])
print(json.dumps(rows, indent=2))
