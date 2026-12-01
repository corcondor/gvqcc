#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""QV2 overlay. Matt Liston / Syed Asad Ali; preserve upstream NOTICE/LICENSE."""
import argparse, hashlib, itertools, json, shutil, sys, types, zipfile
from pathlib import Path
SHA='5aa1727788f0d7911bc1b7ff73095d009b11bd6381aa719bcfc73a87e13dfbc5'
MEMBER='runs/20261119T020000Z-dqi-peak/norm_zero_payment.py'
TERMS='runs/20261119T020200Z-return-payments/minorcircuit_22187.json'
FREEZE='repo/runs/20261119T035200Z-dqi-split-finish/jet_terminal17_kit'
OLD='''            for debt in masks:
                builder.push_condition(debt[0])
                builder.ccz(norm[0], norm[1], norm[2])
                builder.pop_condition()'''
NEW='''            # XOR classical phase masks before the common nonlinear gate.
            # Restore the original record before freeing it.
            debt = masks[0]
            for extra in masks[1:]: builder.cx(extra[0], debt[0])
            builder.push_condition(debt[0])
            builder.ccz(norm[0], norm[1], norm[2])
            builder.pop_condition()
            for extra in reversed(masks[1:]): builder.cx(extra[0], debt[0])'''
def sha(x):return hashlib.sha256(x).hexdigest()
def patch(code):
    assert code.count(OLD)==1
    return code.replace(OLD,NEW)
def mul(a,b,mod=0x1053,width=12):
    z=0
    while b:
        if b&1:z^=a
        a<<=1;b>>=1
        if a>>width:a^=mod
    return z
def verify_tensor(ts):
    for i in range(12):
        for j in range(12):
            s=0
            for a,b,c in ts:
                if (a>>i)&(b>>j)&1:s^=c
            assert s==mul(1<<i,1<<j)|(mul(1<<i,mul(1<<j,1<<j))<<12)
class Builder:
    def __init__(self,norm,masks,g):
        self.q={i:(norm>>i)&1 for i in range(3)};self.b={i:v for i,v in enumerate(masks)};self.stack=[g];self.phase=0;self.paid=0;self.freed=[]
    def x(self,qs):
        if self.stack[-1]:
            for q in qs:self.q[q]^=1
    def cx(self,a,b):
        if self.stack[-1]:self.b[b]^=self.b[a]
    def push_condition(self,m):self.stack.append(self.stack[-1]&self.b[m])
    def pop_condition(self):self.stack.pop()
    def ccz(self,a,b,c):
        if self.stack[-1]:self.paid+=1;self.phase^=self.q[a]&self.q[b]&self.q[c]
    def free(self,m):self.freed.extend(m)
def run(code,norm,ms,g,omit):
    mod=types.ModuleType('nested_norm_inverse')
    def inverse(b,qs):
        if b.stack[-1]:
            x=sum(b.q[q]<<i for i,q in enumerate(qs));z=0 if not x else next(i for i in range(1,8) if mul(x,i,11,3)==1)
            for i,q in enumerate(qs):b.q[q]=(z>>i)&1
    mod.inverse_three=inverse;prior=sys.modules.get(mod.__name__);sys.modules[mod.__name__]=mod
    try:
        ns={};exec(compile(code,'norm_zero_payment.py','exec'),ns)
        b=Builder(norm,ms,g)
        with ns['at_inverse']([[i] for i in range(len(ms))],omit=omit):mod.inverse_three(b,[0,1,2])
        assert b.b==dict(enumerate(ms)) and b.freed==list(range(len(ms))) and b.stack==[g]
        return tuple(b.q.values()),b.phase,b.paid
    finally:
        if prior is None:sys.modules.pop(mod.__name__,None)
        else:sys.modules[mod.__name__]=prior
def verify_local(code):
    new=patch(code);count=0;totals={}
    for n in (0,1,2):
        a=b=0
        for v,ms,g,omit in itertools.product(range(8),list(itertools.product((0,1),repeat=n)),(0,1),(False,True)):
            x,y=run(code,v,ms,g,omit),run(new,v,ms,g,omit)
            assert x[:2]==y[:2] and y[2]<=x[2]
            if g and not omit:a+=x[2];b+=y[2]
            count+=1
        totals[str(n)]={'old_sum':a,'new_sum':b,'uniform_cases':8*(2**n)}
    assert totals['2']=={'old_sum':32,'new_sum':16,'uniform_cases':32}
    return {'local_cases':count,'phase_or_value_errors':0,'paid':totals}
def prepare(kit,dest,mode):
    shutil.copytree(kit,dest)
    p=dest/FREEZE/'source_zip';orig=p.read_bytes();assert sha(orig)==SHA
    with zipfile.ZipFile(p) as z:files={n:z.read(n) for n in z.namelist()}
    manifest=dest/FREEZE/'sources.json';d=json.loads(manifest.read_text());assert d['files']=={k:sha(v) for k,v in files.items()}
    if mode in ('xor','both'):files[MEMBER]=patch(files[MEMBER].decode()).encode()
    with zipfile.ZipFile(p,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for name,data in files.items():z.writestr(name,data)
    d['files']={k:sha(v) for k,v in files.items()};manifest.write_text(json.dumps(d,indent=2)+'\n')
    e=dest/FREEZE/'frozen_entry.py';s=e.read_text();assert s.count(SHA)==1;s=s.replace(SHA,sha(p.read_bytes()))
    if mode in ('shared','both'):
        assert s.count('--norm-pay --first-tail')==1;s=s.replace('--norm-pay --first-tail','--norm-pay --free-norm-pay --first-tail')
    e.write_text(s)
    r=dest/'rebuild.py';s=r.read_text();anchor="sys.exit(0 if rc == 0 and res.get('match') else 1)";assert s.count(anchor)==1
    r.write_text(s.replace(anchor,"sys.exit(0 if rc == 0 and res.get('dqi_sha256') else 1)"))
    return {'mode':mode,'overlay_sha256':sha(p.read_bytes()),'official':False}
def main():
    p=argparse.ArgumentParser();p.add_argument('kit',type=Path);p.add_argument('--prepare',type=Path);p.add_argument('--mode',choices=('xor','shared','both'),default='xor');a=p.parse_args()
    src=a.kit/FREEZE/'source_zip';assert sha(src.read_bytes())==SHA
    with zipfile.ZipFile(src) as z:
        terms=json.loads(z.read(TERMS))['terms'];code=z.read(MEMBER).decode()
    verify_tensor(terms);assert len(terms)==62
    report=verify_local(code);report.update(rank62_basis_checks=144,source_archive_sha256=SHA)
    Path('rank62.txt').write_text('\n'.join(' '.join(map(str,t)) for t in terms)+'\n')
    if a.prepare:report['prepared']=prepare(a.kit,a.prepare,a.mode)
    print(json.dumps(report,indent=2))
if __name__=='__main__':main()
