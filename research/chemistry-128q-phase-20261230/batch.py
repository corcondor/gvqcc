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

def phase_circuit(masks, at, base):
    """Every initial measurement occupies base+j. Ephemeral sums use distinct
    bits at or above at, known to start at zero. Return list and end index."""
    lines=[]
    cache={1<<j:base+j for j in range(max((v.bit_length()for v in masks.values()),default=0))}
    def invert(src,dst):
        lines.append(f'BIT_INVERT b{dst} if b{src}')
    def encode(v):
        nonlocal at
        if v in cache: return cache[v]
        p=((v.bit_length()-1)+(v&-v).bit_length())//2
        lo=v&((1<<p)-1)
        hi=v^lo
        i,j=encode(lo),encode(hi)
        dst=at;at+=1
        invert(i,dst);invert(j,dst)
        cache[v]=dst
        return dst
    def emit(pair,c):
        a,b=pair
        gate='NEG' if a==128 else f'Z q{a}' if b==128 else f'CZ q{a} q{b}'
        lines.append(f'{gate} if b{c}')
    sets=defaultdict(list)
    for pair,m in sorted(masks.items()):sets[m].append(pair)
    # Choose one-bit steps when possible. The accumulator can be toggled
    # between packed high and low parts and revisited at most once per value.
    for v in sets:
        if v in cache:
            for pair in sets[v]:emit(pair,cache[v])
    pool=[v for v in sets if v not in cache]
    if pool:
        t=0
        acc=at;at+=1
        while pool:
            j=min(range(len(pool)),key=lambda i:(pool[i]^t).bit_count())
            v=pool[j];pool[j]=pool[-1];pool.pop()
            d=v^t
            if d.bit_count()<=3:
                for i in ones(d):invert(base+i,acc)
            else:
                for p in range(0,d.bit_length(),7):
                    a=d&(127<<p)
                    if a:invert(encode(a),acc)
            for pair in sets[v]:emit(pair,acc)
            t=v
    return lines,at

def compile_group(g,base):
    new=[f'HMR q{q} b{base+j}' for j,(q,_) in enumerate(g)]
    b,at=phase_circuit(trans(g),base+len(g),base)
    return new+b,at

def optimize(c):
    s=str(c).splitlines()
    # Require that only the most recent outcome drives a phase and that
    # no other instruction reads a measurement after its region.
    bit=None
    for line in s:
        op,*a=line.split()
        if op=='HMR' and len(a)==2:bit=a[-1]
        elif op in ('Z','CZ','NEG') and a[-2:]==['if',bit]:pass
        elif op in ('X','CX','CCX','REGISTER','APPEND_TO_REGISTER') and 'if' not in a:pass
        else:return c
    if c.num_qubits>128:return c
    out=[]
    end=0
    top=c.num_bits
    for lo,hi,g in clusters(s):
        if len(g)<2:continue
        new,nxt=compile_group(g,top)
        if len(new)<hi-lo:
            out.extend(s[end:lo])
            out.extend(new)
            end=hi
            top=nxt
    out.extend(s[end:])
    return km.Circuit('\n'.join(out))
