#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Independent binary KMB v2 port of upstream deferred repair.
Source: https://www.kaggle.com/code/mizeroluckygall/quantum-circuits-33-40-deferred-phase-repair v17.
Original builder Syed Asad Ali; Team ThemBones (Danish Ali), Rithvik Redrouthu,
varianceofx, evgendvorkin, maoxin123; deferred repair Elias T.-H. Shieh and team.
Modified: independent binary parsing, serialization and hash validation.
Retain the inherited merge.py NOTICE and LICENSE.txt when redistributing.
"""
import argparse, collections, hashlib, json, struct
from pathlib import Path
H=struct.Struct('<16s4I9Q'); P=struct.Struct('<QQ')
MAGIC=bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf')
OPS={'NEG':0,'POP_CONDITION':1,'PUSH_CONDITION':1,'Z':0x10,'X':0x11,'R':0x12,'Z_POW':0x13,'HMR':0x50,'CZ':0x20,'CX':0x21,'SWAP':0x22,'CCZ':0x30,'CCX':0x31,'CSWAP':0x32,'BIT_STORE0':0x40,'BIT_STORE1':0x41,'BIT_INVERT':0x42}
def check(x,m):
    if not x: raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def read(data):
    h=list(H.unpack_from(data));check(h[0]==MAGIC and h[1]==2 and h[-2:]==[0,0],'KMB v2 tag-free only')
    off=H.size;regs=[]
    def packet(k):
        nonlocal off
        t,n=P.unpack_from(data,off);check(t==k and off+P.size+n<=len(data),'packet mismatch')
        off+=P.size;r=data[off:off+n];off+=n;return r
    for _ in range(h[4]):regs.append(packet(0))
    streams={k:packet(k) for k in range(1,12)};check(off==len(data) and streams[11]==bytes(8),'trailing data')
    ptr=[0]*12
    def pop(k,n):
        start=ptr[k];ptr[k]+=n;v=streams[k][start:start+n];check(len(v)==n,'stream underflow');return v
    rows=[]
    for op in streams[1]:
        ks={0:(),1:(7,),2:(5,6),3:(2,3,4)}[(op>>4)&3]
        q=tuple(struct.unpack('<I',pop(k,4))[0] for k in ks)
        bit=struct.unpack('<I',pop(8,4))[0] if op&0x40 else None
        cond=struct.unpack('<I',pop(9,4))[0] if op&0x80 else None
        ang=pop(10,16) if op&0x7f==0x13 else None
        rows.append((op,q,bit,cond,ang))
    check(all(ptr[k]==len(streams[k]) for k in range(2,11)),'column lengths')
    check(len(rows)==h[5],'operation count');return h,regs,rows
def write(h,regs,rows):
    h=h[:];s={k:bytearray() for k in range(1,12)};s[11]=bytearray(8)
    qmax=h[2]-1;bmax=h[3]-1
    for op,q,bit,cond,ang in rows:
        s[1].append(op);ks={0:(),1:(7,),2:(5,6),3:(2,3,4)}[(op>>4)&3]
        check(len(ks)==len(q),'arity')
        for k,v in zip(ks,q):s[k]+=struct.pack('<I',v);qmax=max(qmax,v)
        if bit is not None:s[8]+=struct.pack('<I',bit);bmax=max(bmax,bit)
        if cond is not None:s[9]+=struct.pack('<I',cond);bmax=max(bmax,cond)
        if ang is not None:s[10]+=ang
    h[2]=qmax+1;h[3]=bmax+1;h[5:12]=[len(s[1]),len(s[2])//4,len(s[5])//4,len(s[7])//4,len(s[8])//4,len(s[9])//4,len(s[10])//16]
    return H.pack(*h)+b''.join(P.pack(0,len(r))+r for r in regs)+b''.join(P.pack(k,len(v))+v for k,v in s.items())
def parse(line):
    a=line.split();op=OPS[a[0]];q=tuple(int(t[1:]) for t in a[1:] if t.startswith('q'));bit=None;cond=None
    if 'if' in a:cond=int(a[-1][1:]);op|=0x80
    if a[0]=='HMR':bit=int(a[2][1:])
    return (op,q,bit,cond,None)
def apply(rows,patches):
    starts={p['start']:p for p in patches};insert=collections.defaultdict(list)
    for p in patches:
        for cut,qs,bits in p['edits']:
            op=(0,0x10,0x20)[len(qs)];q=tuple(qs)
            if len(bits)==1:insert[cut].append((op|0x80,q,None,bits[0],None))
            elif bits:
                insert[cut].extend((0x81,(),None,b,None) for b in bits)
                insert[cut].append((op,q,None,None,None))
                insert[cut].extend((1,(),None,None,None) for b in bits)
            else:insert[cut].append((op,q,None,None,None))
    out=[];i=0
    while i<=len(rows):
        out.extend(insert[i]);p=starts.get(i)
        if p is not None:out.extend(parse(s) for s in p['body']);i=p['stop']
        else:
            if i<len(rows):out.append(rows[i])
            i+=1
    return out
def reconstruct(raw):
    p=json.loads(Path(__file__).with_name('deferred_patches.json').read_text())
    check(sha(raw)==p['source_sha256'],'source SHA mismatch');h,r,rows=read(raw)
    check(write(h,r,rows)==raw,'source roundtrip mismatch')
    new=apply(rows,p['patches']);out=write(h,r,new)
    check(sha(out)==p['target_sha256'],'target SHA mismatch')
    check(read(out)[2]==new,'target roundtrip mismatch');return out
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('base',type=Path);a.add_argument('out',type=Path);v=a.parse_args()
    raw=v.base.read_bytes();out=reconstruct(raw)
    with v.out.open('xb') as f:f.write(out)
    print(json.dumps({'source':sha(raw),'target':sha(out),'header_before':H.unpack_from(raw)[1:],'header_after':H.unpack_from(out)[1:]}))
