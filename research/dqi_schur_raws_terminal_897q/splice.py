"""Raw-S projective Thiele prefix + Schur/Forney stage + exact inverse prefix.
Research only. No host-supplied decoder intermediate; exact public mask adjoint.
"""
import argparse, hashlib, json, struct, pathlib, numpy as np
P=pathlib.Path
MAGIC=bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf'); PUB=49140
PARENT_SHA='21c0341ad693bf054089408682018dac04015e7be90d191aed789f3e10ba3a7b'
FAST_SHA='d45d68728e0fb4496bf7f7062452ffc0743a04b5c3b12e8cc7809be0b2157b82'
SLOW_SHA='f5dbf98dddca8d58542fef21941d944ba815feef72da6c4d1e9293b9138a4676'
TERMINAL_SHA='db2076fd301dc6cf6396b4e5942017855052567f89416a0a135ef2360452a98d'
FRONT=9245732; BACK=46622967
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
def slice_stage(s,start,end):
 d={1:np.asarray(s[1][start:end])}
 for k in range(2,10):
  ar=s[1][:start]; ar2=s[1][start:end]
  def n(o):
   return np.count_nonzero(((o>>4)&3)==(3 if k<=4 else 2 if k<=6 else 1)) if k<=7 else np.count_nonzero(o & (64 if k==8 else 128))
  i=n(ar);j=i+n(ar2);d[k]=np.asarray(s[k][i:j])
 return d
EX=[];LOG=[-1]*4096;x=1
for _ in range(4095):
 LOG[x]=len(EX);EX.append(x);x<<=1
 if x&4096:x^=0x1053
assert x==1;EX*=2
def mul(a,b):return EX[LOG[a]+LOG[b]] if a and b else 0
def inv(a):return EX[4095-LOG[a]] if a else 0
def mask_rows():
 out=[]
 for x in EX[:4095]:
  g=1
  for t in range(70):g=mul(g,x^t)
  h=inv(mul(x,g));out.extend([tuple(j for j in range(12) if (mul(1<<i,h)>>j)&1) for i in range(12)])
 return out
def change_scan(d,maskmap):
 o=d[1];inds=np.flatnonzero(o&128);cs=d[9];assert len(inds)==len(cs)
 ii=np.flatnonzero(cs<PUB);pos=inds[ii];assert np.all(o[pos]==160)
 assert len(ii)==PUB and np.array_equal(cs[ii],np.arange(PUB))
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
 p=argparse.ArgumentParser();p.add_argument('parent',type=P);p.add_argument('stage',type=P);p.add_argument('out',type=P);a=p.parse_args()
 assert sha(a.parent)==PARENT_SHA;stage_sha=sha(a.stage);assert stage_sha in (SLOW_SHA,FAST_SHA,TERMINAL_SHA)
 q,b,regs,parent=read(a.parent);q2,b2,_,stage=read(a.stage);assert (q,b,q2)==(900,51239,897)
 back=BACK;assert len(parent[1])==55871494
 qm=np.arange(900,dtype=np.uint32)
 for i in range(70):
  w=2*i if i<35 else 2*(i-35)+1;qm[12*i:12*i+12]=np.arange(12*w,12*w+12)
 assert len(np.unique(qm))==900
 pieces=[slice_stage(parent,0,FRONT)]
 sm={k:np.asarray(v) for k,v in stage.items()};sm,maskstats=change_scan(sm,mask_rows())
 for k in range(2,8):sm[k]=qm[sm[k]]
 for k in (8,9):sm[k]=np.where(sm[k]>=PUB,sm[k]+(b-PUB),sm[k]).astype('<u4')
 pieces+=[sm,slice_stage(parent,back,len(parent[1]))]
 B=b+b2-PUB;counts=[]
 for part in pieces:
  cc=np.bincount(part[1],minlength=256);counts.append({'ops':len(part[1]),'CCX':int(cc[49]),'CCZ':int(cc[48]),'HMR':int(cc[80]),'paid':int(cc[49]+cc[48])})
  for k in range(2,10):assert len(part[k])==np.count_nonzero(selection(part,k))
  for k in range(2,8):assert not len(part[k]) or int(part[k].max())<900
  for k in (8,9):assert not len(part[k]) or int(part[k].max())<B
 assert counts[0]['paid']==counts[2]['paid']==211128
 assert counts[1]['paid']=={SLOW_SHA:255815,FAST_SHA:203735,TERMINAL_SHA:202043}[stage_sha]
 q=1+max(int(d[k].max()) for d in pieces for k in range(2,8) if len(d[k]));assert q==897
 sizes={k:sum(len(d[k]) for d in pieces) for k in range(1,10)};paid=sum(z['paid'] for z in counts)
 with open(a.out,'wb') as f:
  f.write(MAGIC+struct.pack('<4I',2,q,B,len(regs))+struct.pack('<9Q',sizes[1],paid,sizes[5],sizes[7],sizes[8],sizes[9],0,0,0))
  for r in regs:f.write(struct.pack('<2Q',0,len(r))+r)
  for k in range(1,10):
   f.write(struct.pack('<2Q',k,sizes[k]*(1 if k==1 else 4)))
   for part in pieces:part[k].tofile(f)
  f.write(struct.pack('<5Q',10,0,11,8,0))
 rec={'scope':'raw-S to phase to raw-S; regular chart only; experimental, not adopted','parent_sha256':PARENT_SHA,'stage_sha256':stage_sha,'sha256':sha(a.out),'Q':q,'classical_bits':B,'ops':sizes[1],'paid':paid,'CCX':sum(z['CCX'] for z in counts),'CCZ':sum(z['CCZ'] for z in counts),'HMR':sum(z['HMR'] for z in counts),'front_cut':FRONT,'inverse_cut':back,'pieces':counts,'mask_correction':maskstats,'no_host_intermediate':True}
 a.out.with_suffix('.json').write_text(json.dumps(rec,indent=2)+'\n');print(json.dumps(rec),flush=True)
if __name__=='__main__':main()
