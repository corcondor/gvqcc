"""Independent exact interpreter of serialized KMB v2 ANGLE circuits.

No imports from the emitter or kickmix. Boolean wire functions are represented
by bitsets of every legal address. Each HMR occurrence introduces a distinct
formal variable, even when the classical destination is reused. This certifies
the reachable basis-state transition and all relative measurement phases; it
is not an official score or a physical quantum-device execution.
"""
from __future__ import annotations
import argparse, collections, hashlib, json, struct, time
from pathlib import Path
import numpy as np
import os
J=int(os.environ.get("ANGLE_J","2")); BETA=int(os.environ.get("ANGLE_BETA","13"))

ARITY = {0x00:0, 0x10:1, 0x11:1, 0x20:2, 0x21:2, 0x22:2, 0x30:3, 0x31:3, 0x50:1}
COLS = {0:(), 1:(7,), 2:(5,6), 3:(2,3,4)}

def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def parse(path):
    path=Path(path); data=path.read_bytes()
    if len(data)<104: raise ValueError('short KMB header')
    h=struct.unpack_from('<4I9Q',data,16)
    if h[0]!=2: raise ValueError('unsupported KMB version')
    secs={}; regs={}; pos=104
    while pos<len(data):
        if pos+16>len(data): raise ValueError('short section header')
        kind,n=struct.unpack_from('<QQ',data,pos); pos+=16
        if pos+n>len(data): raise ValueError('section exceeds file')
        raw=data[pos:pos+n]; pos+=n
        if kind==0:
            if len(raw)<8: raise ValueError('short register')
            nl,nq=struct.unpack_from('<II',raw)
            if n!=8+nl+4*nq: raise ValueError('register length')
            name=raw[8:8+nl].decode('utf8')
            ids=struct.unpack_from('<'+'I'*nq,raw,8+nl)
            if name in regs or any(not(q&0x80000000) for q in ids): raise ValueError('invalid public register')
            regs[name]=tuple(q&0x7fffffff for q in ids)
        else:
            if kind in secs: raise ValueError('duplicate section')
            secs[kind]=raw
    if len(regs)!=h[3] or set(regs)!={'selection',*(f'word_{j}' for j in range(J))}: raise ValueError('register set')
    pub=regs['selection']+sum((regs[f'word_{j}'] for j in range(J)),())
    if len(regs['selection'])!=11 or any(len(regs[f'word_{j}'])!=BETA for j in range(J)): raise ValueError('register width')
    if len(set(pub))!=len(pub) or any(q>=h[1] for q in pub): raise ValueError('register overlap/range')
    if set(secs)-set(range(1,12)): raise ValueError('unknown section')
    if secs.get(10,b'') or any(secs.get(11,b'')): raise ValueError('unsupported auxiliary section')
    if not set(range(1,10))<=set(secs): raise ValueError('missing columns')
    nums={k:struct.unpack('<'+'I'*(len(secs[k])//4),secs[k]) for k in range(2,10)}
    cur={k:0 for k in nums}
    def take(k):
        v=nums[k][cur[k]];cur[k]+=1;return v
    ops=[];counts=collections.Counter()
    for raw in secs[1]:
        base=raw&127
        if base not in ARITY: raise ValueError(f'unsupported opcode {raw}')
        if raw&128 and base in (0x11,0x21,0x31,0x50): raise ValueError('outcome-dependent wire values unsupported')
        wires=tuple(take(c) for c in COLS[ARITY[base]])
        if len(set(wires))!=len(wires) or any(q>=h[1] for q in wires): raise ValueError('wire alias/range')
        measurement=take(8) if raw&64 else None
        condition=take(9) if raw&128 else None
        if any(x is not None and x>=h[2] for x in (measurement,condition)): raise ValueError('classical bit range')
        ops.append((raw,wires,measurement,condition));counts[raw]+=1
    if any(cur[k]!=len(nums[k]) for k in nums): raise ValueError('unconsumed operand column')
    actual=(len(ops),sum(v for k,v in counts.items() if k&127 in (0x30,0x31)),len(nums[5]),len(nums[7]),len(nums[8]),len(nums[9]))
    if tuple(h[4:10])!=actual: raise ValueError(('header counts',h[4:10],actual))
    return dict(path=str(path),header=h,registers=regs,ops=ops,counts=dict(counts),sha256=sha(path),paid_toffoli=actual[1])

def packed(values):
    return int.from_bytes(np.packbits(np.asarray(values,dtype=np.uint8),bitorder='little').tobytes(),'little')

def targets(aw):
    n=len(aw)
    if aw.ndim!=2 or aw.shape[1]!=75 or not 1<=len(aw)<=2048 or np.any(aw<0) or np.any(aw>=1<<BETA): raise ValueError('angle_words contract')
    aw=np.pad(aw,((0,0),(0,(-75)%J)))
    return [[0]*(J*BETA)]+[[packed((aw[:,J*k+j]>>b)&1) for j in range(J) for b in range(BETA)] for k in range((75+J-1)//J)]

def initial(c,words,n):
    s=[0]*c['header'][1]
    for b,q in enumerate(c['registers']['selection']): s[q]=packed((np.arange(n)>>b)&1)
    for q,w in zip(sum((c['registers'][f'word_{j}'] for j in range(J)),()),words): s[q]=w
    return s

def run(c,s,mask,drop=None):
    debt=[];slots={};constant=0
    for i,(raw,q,m,cond) in enumerate(c['ops']):
        if i==drop: continue
        base=raw&127
        if base==0x11: s[q[0]]^=mask
        elif base==0x21: s[q[1]]^=s[q[0]]
        elif base==0x22: s[q[0]],s[q[1]]=s[q[1]],s[q[0]]
        elif base==0x31: s[q[2]]^=s[q[0]]&s[q[1]]
        elif base==0x50:
            slots[m]=len(debt);debt.append(s[q[0]]);s[q[0]]=0
        else:
            v=mask
            for w in q: v&=s[w]
            if cond is None: constant^=v
            else:
                if cond not in slots: raise ValueError('phase conditioned on unwritten bit')
                debt[slots[cond]]^=v
    return debt,constant

def compare(c,s,expected,debt,constant,n):
    sel=c['registers']['selection'];wires=sum((c['registers'][f'word_{j}'] for j in range(J)),())
    sm=wm=work=phase=0
    for b,q in enumerate(sel): sm|=s[q]^packed((np.arange(n)>>b)&1)
    for q,w in zip(wires,expected): wm|=s[q]^w
    for q,v in enumerate(s):
        if q not in sel and q not in wires: work|=v
    phase=constant
    for v in debt: phase|=v
    bad=sm|wm|work|phase
    return dict(pass_all=bad==0,selection_bad_addresses=sm.bit_count(),word_bad_addresses=wm.bit_count(),scratch_bad_addresses=work.bit_count(),phase_bad_addresses=phase.bit_count(),nonzero_hmr_coefficients=sum(bool(x) for x in debt),constant_phase_bad_addresses=constant.bit_count(),hmr_events=len(debt),first_bad_address=(bad&-bad).bit_length()-1 if bad else None)

def endpoint(c,before,after,n,drop=None):
    s=initial(c,before,n);debt,constant=run(c,s,(1<<n)-1,drop)
    return compare(c,s,after,debt,constant,n)

def verify_family(directory,npz=None):
    start=time.time();directory=Path(directory);npz=Path(npz) if npz else directory/'submission.npz'
    with np.load(npz) as d: aw=d['angle_words']
    tgt=targets(aw);n=len(aw);cs=[parse(directory/f'angle_k_{k}.kmb') for k in range((75+J-1)//J)]
    if any(c['registers']!=cs[0]['registers'] for c in cs): raise ValueError('family ABI mismatch')
    records=[];s=initial(cs[0],tgt[0],n);s.extend([0]*(max(c['header'][1] for c in cs)-len(s)))
    for direction in (1,-1):
        for k in (range((75+J-1)//J) if direction==1 else reversed(range((75+J-1)//J))):
            c=cs[k];debt,constant=run(c,s,(1<<n)-1)
            rec=compare(c,s,tgt[k+1 if direction==1 else k],debt,constant,n)
            rec.update(k=k,direction=direction,legal_addresses=n,sha256=c['sha256'],paid_toffoli=c['paid_toffoli'],instructions=len(c['ops']))
            records.append(rec)
    return dict(pass_all=all(r['pass_all'] for r in records),npz_sha256=sha(npz),paid_toffoli_per_pass=sum(c['paid_toffoli'] for c in cs),instructions_per_pass=sum(len(c['ops']) for c in cs),qubits=max(c['header'][1] for c in cs),transitions=n*2*len(cs),phase_coefficients=sum(r['hmr_events'] for r in records),phase_address_checks=n*sum(r['hmr_events'] for r in records),records=records,elapsed_seconds=time.time()-start,official=False,physical_device=False)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('directory');p.add_argument('--npz');p.add_argument('--out',required=True);a=p.parse_args()
    result=verify_family(a.directory,a.npz);Path(a.out).write_text(json.dumps(result,indent=2))
    print(json.dumps({k:v for k,v in result.items() if k!='records'},indent=2),flush=True)
    raise SystemExit(0 if result['pass_all'] else 1)
