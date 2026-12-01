#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Rebuild the exact 41-window diagnostic tape from the pinned c04bf1d0 parent.
No score, submission, or complete 35Q claim. See inherited NOTICE/LICENSE.
The patch manifest is a serialized edit receipt, not a claimed whole-program proof.
"""
import base64, hashlib, inspect, json, random, sys, zlib
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'r3262_maoxin36'))
import merge
import full_domain as fd
from build_deferred import read,write,reconstruct,sha

PARENT='c04bf1d09ff7e51bede10680cdeef79e87781dfa5c179fa2bea34f28a4cafa87'
TARGET='591733a37ade9d87d79682b14a8d2c6ab773e5202663ca9409a84cb4228520e0'
PAYLOAD='244ffe3e6049fef7146cc6679889a7a528f8d8e65fad7166a60561b63f812648'
import lzma
raw=reconstruct(lzma.decompress(base64.b64decode(merge.DONOR_B64,validate=True)))
assert sha(raw)==PARENT
h,regs,old=read(raw)
data=(HERE/'combined_patches.b64').read_bytes().strip()
assert hashlib.sha256(data).hexdigest()==PAYLOAD
patches=json.loads(zlib.decompress(base64.b64decode(data,validate=True)))
assert len(patches)==41
new=[];at=0
for a,b,rs in patches:
    assert at<=a<b<=len(old)
    new+=old[at:a]+[(op,tuple(q),bit,cond,bytes.fromhex(ang) if ang is not None else None) for op,q,bit,cond,ang in rs]
    at=b
new+=old[at:]
candidate=write(h,regs,new)
assert sha(candidate)==TARGET and len(new)==36963
assert read(candidate)[0][2]==36
assert sum(r[0]&127 in (48,49,50) for r in new)==1803
Path('atlas36_RESEARCH.kmb').write_bytes(candidate)
# Reuse the independent evaluator, extending its classical outcome array.
run_src=inspect.getsource(fd.run).replace('b=[0]*2125','b=[0]*4096')
assert run_src!=inspect.getsource(fd.run)
exec(run_src,fd.__dict__)
rng=random.Random(944277);panels=[]
for passno in range(2):
    d=dict(shots=0,old_paid=0,new_paid=0,phase=0,state=0,rotation=0,tol=0,margin=2**64-1)
    for start in range(1,fd.MAX_X+1,65536):
        xs=np.arange(start,min(start+65536,fd.MAX_X+1),dtype=np.uint64)
        n=len(xs);x=[fd.to_mask((xs>>i)&1) for i in range(22)]
        m=[rng.getrandbits(n) for _ in range(2149)]+[0]*(4096-2149)
        q0,p0,r0,c0,*_=fd.run(old,x,m,n);q1,p1,r1,c1,*_=fd.run(new,x,m,n)
        st=rot=0
        for i,(a,b) in enumerate(zip(q0,q1)):
            st|=a^b;st|=b^(x[i] if i<22 else 0)
        assert len(r0)==len(r1)
        for (a,b),(c,e) in zip(r0,r1):
            assert a==c;rot|=b^e
        target,tol=fd.reference(xs);phase=fd.phase_units(p1,r1,n);err=phase-target;err=np.minimum(err,-err)
        d['shots']+=n;d['old_paid']+=c0;d['new_paid']+=c1;d['phase']+=(p0^p1).bit_count();d['state']+=st.bit_count();d['rotation']+=rot.bit_count()
        d['tol']+=int(np.count_nonzero(err>tol));d['margin']=min(d['margin'],int(np.min(tol.astype(np.int64)-err.astype(np.int64))))
    assert not any(d[k] for k in ('phase','state','rotation','tol'))
    assert d['new_paid']-d['old_paid']==39*d['shots']
    panels.append(d);print(json.dumps(d),flush=True)
Path('atlas_replay.json').write_text(json.dumps(dict(source=PARENT,target=TARGET,physical_width=36,panels=panels),indent=2)+'\n')
