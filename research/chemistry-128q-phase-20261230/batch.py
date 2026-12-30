"""Batch independent measurement phases, with an XOR network for shared guards."""
from collections import defaultdict
import kickmix as km

def ones(v):
    while v:
        bit = v & -v
        yield bit.bit_length()-1
        v ^= bit

def change(s, t):
    if s in t: t.remove(s)
    else: t.add(s)

def parse(lines, start):
    # Isolate a correction whose affine action on qubits is the identity.
    # The measured qubit has just been reset and may be used as a clean wire.
    q,bit=lines[start].split()[1:]
    q=int(q[1:])
    val = [1<<i for i in range(128)]
    val[q]=0
    phase=set()
    last=None
    dirty=set()
    for j in range(start+1, len(lines)):
        op,*p=lines[j].split()
        if op in ('Z','CZ','NEG') and p[-2:]==['if',bit]:
            factors=[val[int(x[1:])] for x in p[:-2]]
            if len(factors)<2: factors += [1<<128]*(2-len(factors))
            if len(factors)!=2: raise ValueError(lines[j])
            for x in ones(factors[0]):
                for y in ones(factors[1]):
                    change((min(x,y),max(x,y)),phase)
            last=j
        elif op in ('CX','X') and 'if' not in p:
            dst=int(p[-1][1:])
            val[dst]^=val[int(p[0][1:])] if op=='CX' else 1<<128
            if val[dst] != (1<<dst if dst!=q else 0): dirty.add(dst)
            else: dirty.discard(dst)
        else: break
    if last is None or dirty: return None
    return q,phase,j

def clusters(lines):
    i=0
    while i<len(lines):
        if not lines[i].startswith('HMR '):
            i+=1
            continue
        lo=i
        group=[]
        used=set()
        while i<len(lines) and lines[i].startswith('HMR '):
            step=parse(lines,i)
            if not step or step[0] in used: break
            q,f,i=step
            group.append((q,f))
            used.add(q)
            for pair in f: used.update(pair)
        if group: yield lo,i,group
        else: i+=1

def trans(g):
    masks=defaultdict(int)
    for j,(_,f) in enumerate(g):
        for pair in f:
            a,b=pair
            if a==b: b=128
            masks[a,b]^=1<<j
    return {uv:v for uv,v in masks.items() if v}
