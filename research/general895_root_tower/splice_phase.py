"""Byte-exact nine-stream substitution. No reconstruction of unchanged raw-S charts."""
import hashlib,json,mmap,struct
from pathlib import Path
import numpy as np
H=struct.Struct('<4I9Q');P=struct.Struct('<QQ')
def sha(path):
 with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(path):
 f=open(path,'rb');z=mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ);f.close();h=list(H.unpack_from(z,16));ps=[];off=104
 while off<len(z):
  k,n=P.unpack_from(z,off);off+=16;ps.append((k,off,n));off+=n
 assert off==len(z);return z,h,ps,{k:(off,n) for k,off,n in ps if k}
def offsets(op):
 a=np.frombuffer(op,dtype=np.uint8);c=np.bincount(a,minlength=256);n=[0]*10;n[1]=len(a)
 for k,v in enumerate(c):
  m=(k&48)>>4
  for j in {0:[],1:[7],2:[5,6],3:[2,3,4]}[m]:n[j]+=4*int(v)
  if k&64 and k&127 not in (6,7):n[8]+=4*int(v)
  if k&128:n[9]+=4*int(v)
 return n
def main():
 bp,op,npth=map(Path,('general13.kmb','phase13.kmb','phase14.kmb'));assert sha(bp)=='ea7b818025509962907bd23c8ef4d3b7f4969eb815f88299d0c2abf4bcf4bc36'
 b,h,ps,bd=read(bp);o,ho,_,od=read(op);n,hn,_,nd=read(npth)
 assert h[:4]==ho[:4]==hn[:4]
 off,sz=bd[1];oo,osz=od[1];key=o[oo:oo+65536];at=b.find(key,off,off+sz);hits=[]
 while at!=-1:
  if at+osz<=off+sz and memoryview(b)[at:at+osz]==memoryview(o)[oo:oo+osz]:hits.append(at-off)
  at=b.find(key,at+1,off+sz)
 assert len(hits)==1,hits
 i=hits[0];prefix=offsets(memoryview(b)[off:off+i]);old=offsets(memoryview(o)[oo:oo+osz]);new=offsets(memoryview(n)[nd[1][0]:nd[1][0]+nd[1][1]])
 assert all(od[k][1]==old[k] and nd[k][1]==new[k] for k in range(1,10))
 for k in range(1,10):
  ob,olen=od[k];bb,blen=bd[k];assert prefix[k]+old[k]<=blen
  assert memoryview(b)[bb+prefix[k]:bb+prefix[k]+old[k]]==memoryview(o)[ob:ob+olen],k
 hh=h[:];hh[4:10]=[bd[1][1]-old[1]+new[1]]+[(bd[k][1]-old[k]+new[k])//4 for k in (2,5,7,8,9)]
 out=Path('general14.kmb')
 with open(out,'wb') as f:
  f.write(b[:16]);f.write(H.pack(*hh))
  for k,off,sz in ps:
   if k not in range(1,10):f.write(P.pack(k,sz));f.write(memoryview(b)[off:off+sz]);continue
   f.write(P.pack(k,sz-old[k]+new[k]));f.write(memoryview(b)[off:off+prefix[k]])
   no,ns=nd[k];f.write(memoryview(n)[no:no+ns]);f.write(memoryview(b)[off+prefix[k]+old[k]:off+sz])
 res=dict(source_sha256=sha(bp),old_phase_sha256=sha(op),new_phase_sha256=sha(npth),candidate_sha256=sha(out),width=hh[1],phase_start_op=i,old_ops=h[4],new_ops=hh[4],old_paid=h[5],new_paid=hh[5],saved=h[5]-hh[5],checked_operand_streams=9,all_other_streams_unchanged=True)
 Path('splice_receipt.json').write_text(json.dumps(res,indent=2));print(res)
if __name__=='__main__':main()
