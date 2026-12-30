"""Exact serialized KMB arbitrary-target XOR and HMR coefficient audit.
Tracks affine dependence on 35 independent target bits, rejects target-dependent products.
"""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
from independent_full import parse

def verify(folder,k,W):
 n=len(W);M=(1<<n)-1;pack=lambda x:int.from_bytes(np.packbits(x,bitorder='little').tobytes(),'little');a=[pack((np.arange(n)>>i)&1)for i in range(11)];old=W[:,5*(k-1):5*k] if k else np.zeros((n,5),np.int64);new=W[:,5*k:5*k+5]
 path=folder/f'angle_k_{k}.kmb';ops,h=parse(path);s=a+[0]*(h[1]-11);v=[0]*11+[1<<i for i in range(35)]+[0]*(h[1]-46);want=a+[pack(((old[:,j]^new[:,j])>>i)&1)for j in range(5)for i in range(7)]+[0]*(h[1]-46);wantv=v[:];ph=0;hmr=0;ccx=0;cx=0;first=True
 for op,q,m in ops:
  if op==17:s[q[0]]^=M
  elif op==33:s[q[1]]^=s[q[0]];v[q[1]]^=v[q[0]];cx+=1
  elif op==34:
   for z in (s,v):z[q[0]],z[q[1]]=z[q[1]],z[q[0]]
  elif op==49:
   assert not(v[q[0]] or v[q[1]]);s[q[2]]^=s[q[0]]&s[q[1]];ccx+=1
  elif op==80:
   assert not ph and not v[q[0]];ph=s[q[0]];s[q[0]]=0;hmr+=1;first=False
  else:
   assert not first and m==0 and not any(v[i]for i in q);f=M
   for i in q:f&=s[i]
   ph^=f
 assert not ph and s==want and v==wantv
 return dict(bank=k,width=h[1],operations=len(ops),ccx=ccx,hmr=hmr,phase_coefficient_address_checks=hmr*n,legal_addresses=n,arbitrary_target_bits=35,output_mismatches=0,phase_mismatches=0,sha256=hashlib.sha256(path.read_bytes()).hexdigest())
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('folder',type=Path);p.add_argument('--receipt',type=Path,default=Path('verify_receipt.json'));p.add_argument('--banks',type=int,nargs='*',default=list(range(15)));a=p.parse_args();W=np.load(a.folder/'submission.npz')['angle_words'];rows=[]
 for k in a.banks:
  r=verify(a.folder,k,W);rows.append(r);print(r,flush=True)
 a.receipt.write_text(json.dumps(rows,indent=2)+'\n')
