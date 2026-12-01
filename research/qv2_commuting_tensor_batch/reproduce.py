#!/usr/bin/env python3
"""Exact QV2 physical patch certificate and reproduction, research only."""
import argparse,base64,hashlib,json,mmap,struct
from pathlib import Path
ROOT=Path(__file__).resolve().parent
H=struct.Struct('<4I9Q'); P=struct.Struct('<QQ')
def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def unpack(s):
    d=base64.b64decode(s,validate=True);assert len(d)%4==0
    return [tuple(d[i:i+4]) for i in range(0,len(d),4)]
def xorprod(a,b):
    p=set()
    for x in a:
        for y in b:p.symmetric_difference_update({x|y})
    return p
def run(gs,n):
    q=[{1<<i} for i in range(n)]
    for op,a,b,t in gs:
        if op==17:q[a]^={0}
        elif op==33:q[b]^=q[a]
        elif op==34:q[a],q[b]=q[b],q[a]
        elif op==49:q[t]^=xorprod(q[a],q[b])
        else:raise ValueError(op)
    return q
def validate(d):
    for r in d['regions']:
        old,new=unpack(r['old']),unpack(r['new']);n=len(r['wires'])
        assert len(old)==r['hi']-r['lo']+1 and n==37
        assert run(old,n)==run(new,n)
        assert sum(g[0]==49 for g in old)==24 and sum(g[0]==49 for g in new)==12
        print('physical region',r['lo'],r['hi'],'exact ANF equality, all',n,'output wires; paid 24 -> 12')
def emit_lean(d):
    out=[(ROOT/'Core.lean').read_text().rstrip()]
    for i,r in enumerate(d['regions']):
        for key in ['old','new']:
            out.append('def '+key+str(i)+' : List Gate := [\n  '+',\n  '.join('('+', '.join(map(str,g))+')' for g in unpack(r[key]))+'\n]')
        out.append(f'set_option maxRecDepth 100000 in\nset_option maxHeartbeats 0 in\ntheorem region{i}_anf : run 37 old{i} = run 37 new{i} := by decide\n#print axioms region{i}_anf')
    out.append('end QV2TensorBatch');(ROOT/'TensorBatch.lean').write_text('\n\n'.join(out)+'\n')
def streams(rows,wires):
    a=[bytearray() for _ in range(10)]
    def put(k,v):a[k]+=struct.pack('<I',v)
    for op,x,y,z in rows:
        a[1].append(op)
        if op==49:put(2,wires[x]);put(3,wires[y]);put(4,wires[z])
        elif op in (33,34):put(5,wires[x]);put(6,wires[y])
        elif op==17:put(7,wires[x])
        else:raise ValueError(op)
    return a
def sizes(buf):
    import numpy as np
    c=np.bincount(np.frombuffer(buf,dtype=np.uint8),minlength=256);a=[0]*10;a[1]=len(buf)
    for op,v in enumerate(c):
        if not v:continue
        for k in {0:[],1:[7],2:[5,6],3:[2,3,4]}[(op&48)>>4]:a[k]+=4*int(v)
        if op&64 and op&127 not in (6,7):a[8]+=4*int(v)
        if op&128:a[9]+=4*int(v)
    return a
def apply(d,parent,out):
    assert sha(parent)==d['parent_sha256'],'wrong parent'
    with open(parent,'rb') as f, mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ) as z:
        h=list(H.unpack_from(z,16));assert h[1]==889
        ps=[];off=104;by={}
        while off<len(z):
            k,n=P.unpack_from(z,off);off+=16;ps.append((k,off,n))
            if k:by[k]=(off,n)
            off+=n
        assert off==len(z)
        opoff,nop=by[1];plan={k:[] for k in range(1,10)};delta=[0]*10
        for r in d['regions']:
            prefix=sizes(z[opoff:opoff+r['lo']]);old=streams(unpack(r['old']),r['wires']);new=streams(unpack(r['new']),r['wires'])
            for k in range(1,10):
                bo,bl=by[k];start=prefix[k];assert z[bo+start:bo+start+len(old[k])]==old[k]
                plan[k].append((start,len(old[k]),new[k]));delta[k]+=len(new[k])-len(old[k])
        h[4]+=delta[1]
        for i,k in enumerate((2,5,7,8,9),5):h[i]+=delta[k]//4
        with open(out,'wb') as f:
            f.write(z[:16]);f.write(H.pack(*h))
            for k,off,n in ps:
                if k not in plan:f.write(P.pack(k,n));f.write(z[off:off+n]);continue
                f.write(P.pack(k,n+delta[k]));pos=0
                for start,old,new in plan[k]:
                    assert start>=pos;f.write(z[off+pos:off+start]);f.write(new);pos=start+old
                f.write(z[off+pos:off+n])
    assert sha(out)==d['candidate_sha256'],'candidate hash mismatch';print('full KMB identity PASS',sha(out))
def main():
    p=argparse.ArgumentParser();p.add_argument('--parent',type=Path);p.add_argument('--output',type=Path);p.add_argument('--emit-lean',action='store_true');a=p.parse_args();d=json.loads((ROOT/'regions.json').read_text());validate(d)
    if a.emit_lean:emit_lean(d)
    if a.parent:
        assert a.output;apply(d,a.parent,a.output)
if __name__=='__main__':main()
