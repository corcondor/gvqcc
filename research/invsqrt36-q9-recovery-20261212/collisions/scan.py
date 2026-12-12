"""Exact injectivity audit of linear erasures in early36."""
from pathlib import Path
import json, sys, hashlib, tempfile, subprocess, ctypes
import numpy as np
import kickmix
ROOT = next(p for d in Path(__file__).resolve().parents for p in (d,d/'result')
            if (p/'base'/'sym.py').exists() and (p/'projection'/'early36.kmb').exists())
sys.path.insert(0,str(ROOT/'base'))
import sym
CIRCUIT = ROOT/'projection'/'early36.kmb'
SHA='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
CORE=[13,17,28]
CUTS=[8735,9200,9454,9829,9954,10704,11014,11489,12148,12565,13231,13243,13983,14001,14013,14257,14607,16067,16681,17437,18050,19307,19557]

def pack(state):
    words=np.zeros(sym.N,dtype=np.uint64)
    for j,poly in enumerate(state.q):
        assert not any(poly)
        if poly:
            raw=np.frombuffer(poly[frozenset()].to_bytes((sym.N+7)//8,'little'),dtype=np.uint8)
            words |= np.unpackbits(raw,bitorder='little',count=sym.N).astype(np.uint64)<<j
    return words

def scan(lib,words,wires):
    pos=np.array(wires,dtype=np.uint64)
    counts=np.zeros(1<<len(wires),dtype=np.uint64)
    first=np.zeros(len(counts),dtype=np.uint32)
    second=first.copy()
    ptr=lambda a:ctypes.c_void_p(a.ctypes.data)
    assert lib.scan(ptr(words),sym.N,ptr(pos),len(wires),ptr(counts),ptr(first),ptr(second))==0
    assert not counts[0]
    for i in np.flatnonzero(counts):
        delta=sum(1<<j for b,j in enumerate(wires) if i>>b&1)
        assert words[first[i]-1]^words[second[i]-1] == delta
    return counts,first,second

def spaces(coords,nxt,t,clean):
    L=set(map(int,clean))
    counts=[];best=[]
    lengths={i:min(nxt[q]-t for b,q in enumerate(coords) if i>>b&1) for i in L}
    def grow(base,vals,remaining,span):
        for j,a in enumerate(remaining):
            pivot=1<<(a.bit_length()-1)
            more=[b for b in remaining[j+1:] if not b&pivot and all((a^b^x) in L for x in vals)]
            new=base+[a]; dim=len(new)-1
            if dim>=len(counts):counts.append(0);best.append(None)
            counts[dim]+=1
            dt=min(span,lengths[a])
            quality=(-dt,sum(i.bit_count() for i in new),new)
            if best[dim] is None or quality<best[dim]:best[dim]=quality
            if more:grow(new,vals+[x^a for x in vals],more,dt)
    grow([],[0],sorted(L),99999)
    return counts,[dict(free_ops=-dt,basis=[[q for b,q in enumerate(coords) if i>>b&1] for i in new]) for dt,wt,new in best]

def audit(lib):
    assert hashlib.sha256(CIRCUIT.read_bytes()).hexdigest()==SHA
    s=str(kickmix.Circuit.from_file(str(CIRCUIT))).splitlines()[23:]
    refs={q:[i for i,row in enumerate(s) if f'q{q}' in row.split()] for q in range(36)}
    quiet={q:[max(i for i in refs[q] if i<8700)+1,min(i for i in refs[q] if i>=8700)]
           for q in CORE}
    state=sym.State()
    out=[]
    for t in CUTS:
        state.apply(s[state.clock:t])
        if any(any(poly) for poly in state.q):
            print('skip',t,file=sys.stderr)
            continue
        nxt={q:next((i for i in refs[q] if i>=t),len(s)) for q in range(36)}
        extra=[q for q in range(36) if q not in CORE and state.q[q] and nxt[q]>=t+400]
        endpoints={10704:[7,24,31],13231:[24,31],14001:[31],14013:[22]}
        if t in endpoints:extra=endpoints[t]
        coords=CORE+extra
        assert all(state.q[q] for q in coords)
        words=pack(state)
        counts,first,second=scan(lib,words,coords)
        clean=np.flatnonzero(counts==0)[1:]
        def line(i):
            return [q for j,q in enumerate(coords) if i>>j&1]
        candidates=sorted((min(nxt[q] for q in line(i))-t,int(i).bit_count(),int(i)) for i in clean)
        candidates.sort(key=lambda row:(-row[0],row[1],row[2]))
        examples=[dict(free_ops=dt,wires=line(i)) for dt,weight,i in candidates[:8]]

        space_counts,best=spaces(coords,nxt,t,clean)
        print(t,space_counts,best, file=sys.stderr,flush=True)
        out.append(dict(cut=t,coordinates=coords,first_use=[nxt[q] for q in coords],
                        spaces_by_dimension=space_counts,longest_by_dimension=best,
                        tested=len(counts)-1,injective=len(clean),
                        injective_meeting_core=sum(int(i&7!=0) for i in clean),
                        examples=examples,
                        zero_collision_masks=[int(i) for i in clean],
                        core_counts=[int(c) for c in counts[1:8]],
                        core_witnesses=[[int(a),int(b)] if a else None for a,b in zip(first[1:8],second[1:8])]))
    assert all(row['core_counts']==out[0]['core_counts'] for row in out)
    return dict(sha256=SHA, inputs=sym.N,core=CORE,untouched=quiet,
                direction_tests=sum(r['tested'] for r in out),
                injective=sum(r['injective'] for r in out),
                injective_meeting_core=sum(r['injective_meeting_core'] for r in out),
                cuts=out)

if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:
        binary=Path(tmp)/'scan.so'
        subprocess.run(['g++','-std=c++17','-O3','-shared','-fPIC',str(Path(__file__).with_suffix('.cpp')),'-o',str(binary)],check=True)
        result=audit(ctypes.CDLL(str(binary)))
    print(json.dumps(result,indent=2))
