"""Syed Asad Ali (upstream), corcondor/gvqcc #671. Apache-2.0, see NOTICE.
Modified 2026-12-12 from splice_direct.py. Emit a phase-only stage on
P and N_raw, without an external mask conversion. No raw syndrome prefix.
"""
import argparse, hashlib, json, struct, pathlib, numpy as np
from collections import Counter
P=pathlib.Path
MAGIC=bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf'); PUB=49140
PARENT_SHA='21c0341ad693bf054089408682018dac04015e7be90d191aed789f3e10ba3a7b'
FAST_SHA='d45d68728e0fb4496bf7f7062452ffc0743a04b5c3b12e8cc7809be0b2157b82'
SLOW_SHA='f5dbf98dddca8d58542fef21941d944ba815feef72da6c4d1e9293b9138a4676'
TERMINAL_SHA="db2076fd301dc6cf6396b4e5942017855052567f89416a0a135ef2360452a98d"
DIRECT_SHA="8101ffd0a2a00a31b624bd25db6965b781a4d03848fc91df68c9fc289b5ceb58"
FRONT=9245732; BACK=46622967 # exact macro boundary, not symmetric op length

def sha(p):
 with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(p):
 with open(p,'rb') as f:
  assert f.read(16)==MAGIC
  version,q,b,n=struct.unpack('<4I',f.read(16));assert version==2
  counts=struct.unpack('<9Q',f.read(72));regs=[];s={}
  for _ in range(n):
   k,l=struct.unpack('<2Q',f.read(16));assert k==0;regs.append(f.read(l))
  for k in range(1,10):
   kk,l=struct.unpack('<2Q',f.read(16));assert k==kk;pos=f.tell();s[k]=np.memmap(p,mode='r',offset=pos,shape=(l//(1 if k==1 else 4),),dtype='u1' if k==1 else '<u4');f.seek(l,1)
  assert f.read()==struct.pack('<5Q',10,0,11,8,0)
 assert len(s[1])==counts[0]
 return q,b,regs,s

def selection(s,k):
 o=s[1];arity=(o>>4)&3
 return arity==3 if 2<=k<=4 else arity==2 if k in (5,6) else arity==1 if k==7 else (o&64)!=0 if k==8 else (o&128)!=0

EX=[];LOG=[-1]*4096;x=1
for _ in range(4095):
 LOG[x]=len(EX);EX.append(x);x<<=1
 if x&4096:x^=0x1053
assert x==1;EX*=2

def mul(a,b):return EX[LOG[a]+LOG[b]] if a and b else 0
def inv(a):return EX[4095-LOG[a]] if a else 0

def mask_rows():
 # Modified for raw numerator e*x, invert only x at every nonzero evaluation.
 out=[]
 for x in EX[:4095]:
  h=inv(x)
  out.extend([tuple(j for j in range(12) if (mul(1<<i,h)>>j)&1) for i in range(12)])
 return out

def change_scan(d,maskmap):
 o=d[1];inds=np.flatnonzero(o&128);cs=d[9];assert len(inds)==len(cs)
 ii=np.flatnonzero(cs<PUB);pos=inds[ii];assert np.all(o[pos]==160)
 # Every public mask bit used once in the original full scan.
 assert len(ii)==PUB and np.array_equal(cs[ii],np.arange(PUB))
 assert np.all(o[pos]==160)
 reps=np.ones(len(o),dtype=np.int16)
 lens=np.array([len(maskmap[int(k)]) for k in cs[ii]],dtype=np.int16);reps[pos]=lens
 new={1:np.repeat(o,reps)}
 for k in range(2,9):new[k]=np.repeat(d[k],reps[selection(d,k)])
 nr=np.repeat(cs,reps[selection(d,9)]).copy()
 at=np.cumsum(reps[selection(d,9)],dtype=np.int64)-reps[selection(d,9)]
 for z,j in enumerate(ii):
  old=int(cs[j]);nr[at[j]:at[j]+lens[z]]=np.array(maskmap[old],dtype=np.uint32)+(old//12)*12
 new[9]=nr
 return new,dict(old_public_CZ=len(ii),new_public_CZ=int(lens.sum()),zero_public_CZ=int((lens==0).sum()))

def main():
 import sys
 src,out=map(P,sys.argv[1:3])
 assert sha(src)==DIRECT_SHA
 q,b,regs,s=read(src)
 t,changes=change_scan(s,mask_rows())
 assert q==897
 for k in range(2,10): assert len(t[k])==np.count_nonzero(selection(t,k))
 hist=np.bincount(t[1],minlength=256)
 paid=int(hist[48]+hist[49]);assert paid==190871
 with open(out,'wb') as f:
  f.write(MAGIC+struct.pack('<4I',2,q,b,len(regs))+struct.pack('<9Q',len(t[1]),paid,len(t[5]),len(t[7]),len(t[8]),len(t[9]),0,0,0))
  for r in regs:f.write(struct.pack('<2Q',0,len(r))+r)
  for k in range(1,10):
   f.write(struct.pack('<2Q',k,t[k].nbytes)); t[k].tofile(f)
  f.write(struct.pack('<5Q',10,0,11,8,0))
 rec=dict(input_sha256=sha(src),output_sha256=sha(out),Q=q,ops=len(t[1]),paid=paid,scope='P,N_raw phase stage only',**changes)
 print(rec);out.with_suffix('.json').write_text(json.dumps(rec,indent=2))
if __name__=='__main__':main()
