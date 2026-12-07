# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
import hashlib,json,re
from parent501 import raw
P=Path(__file__).parent
def mul(a,b):
    z=0
    while b:
        if b&1:z^=a
        a<<=1;b>>=1
        if a&64:a^=0x43
    return z
inv=[0]+[next(b for b in range(1,64) if mul(a,b)==1) for a in range(1,64)]
def verify(data):
    ops=[]
    for line in data.decode().splitlines():
        t=line.split();op=t[0]
        if op in ('APPEND_TO_REGISTER','REGISTER'):continue
        w=[int(x[1:]) for x in t[1:] if re.fullmatch(r'q\d+',x)]
        b=int(t[-1][1:]) if op=='HMR' or 'if' in t else None
        ops.append((op,w,b))
    Q=max(max(w,default=-1) for _,w,_ in ops)+1;H=sum(op=='HMR' for op,_,_ in ops);N=4096;F=(1<<N)-1
    initial=[sum(1<<x for x in range(N) if x>>i&1) for i in range(12)]+[0]*(Q-12)
    want=initial[:]
    for i in range(6):want[i+6]^=sum(1<<x for x in range(N) if inv[x&63]>>i&1)
    for h in range(1<<H):
        q=initial[:];phase=0;used=set()
        for op,w,b in ops:
            g=F if b is None or h>>b&1 else 0
            if op=='CX':q[w[1]]^=q[w[0]]&g
            elif op=='X':q[w[0]]^=g
            elif op=='CCX':q[w[2]]^=q[w[0]]&q[w[1]]&g
            elif op=='SWAP':assert g==F;q[w[0]],q[w[1]]=q[w[1]],q[w[0]]
            elif op=='HMR':assert b not in used;used.add(b);phase^=q[w[0]]&g;q[w[0]]=0
            elif op in ('Z','CZ','NEG'):
                for i in w:g&=q[i]
                phase^=g
            else:raise ValueError(op)
        assert len(used)==H and q==want and phase==0,(h,[i for i,(a,b) in enumerate(zip(q,want)) if a!=b],phase.bit_count())
    return {'sha256':hashlib.sha256(data).hexdigest(),'Q':Q,'used_Q':len({i for _,w,_ in ops for i in w}),'CCX':sum(op=='CCX' for op,_,_ in ops),'HMR':H,'ops':len(ops),'checks':N*(1<<H),'errors':0}
if __name__=='__main__':
    r={'scope':'local GF64 XOR-inverse; no full DQI, no Native KickMix, no Lean yet','parent':verify(raw),'candidate':verify((P/'inverse17.kmx').read_bytes())};print(json.dumps(r,indent=2));(P/'receipt.json').write_text(json.dumps(r,indent=2)+'\n')
