"""Retarget the phase readout after skipping the x=1,3-only computation."""
from argparse import ArgumentParser
from pathlib import Path
from hashlib import sha256
import json
import numpy as np
from elide import fit
from trace_kmb import km,replay,rotations,N,target
def main(a):
  p=km.Circuit.from_file(str(a.parent));q=km.Circuit.from_file(str(a.modified));L,M=[str(o).splitlines() for o in (p,q)]
  assert len(L)==len(M) and L[11499]=='CCX q28 q19 q18'
  oldsite=11503; s=11502
  assert L[oldsite].split()[2]==M[s].split()[2] and M[s].startswith('Z_POW q18 ')
  x=np.unique(np.r_[np.arange(1,2800),np.random.default_rng(1641).integers(1,N+1,7500)])
  _,_,old,_=replay(p,L,len(x),-1,{oldsite},set(),xs=x)
  y=np.packbits((x==1)|(x==3),bitorder='little')
  def find(i,q,s):
      if len(s)!=1:return
      v=fit({**{k:x for k,x in enumerate(q)},len(q):s[0]},y)
      if v is not None and v&((1<<36)-1):matches[i]=v
  matches={}
  replay(q,M,len(x),-1,[],set(),xs=x,callback=find)
  k0=len(matches)
  print('matches',k0,flush=True)
  for seed in (-1,17,503):
      if not matches:break
      _,_,old,_=replay(p,L,N,seed,{oldsite},set())
      Y=np.zeros((N+7)//8,np.uint8);Y[0]=5
      def chk(i,q,st):
          if i not in matches:return
          mask=matches[i];z=st[0].copy() if mask>>36 else np.zeros_like(st[0])
          for j,w in enumerate(q):
              if mask>>j&1:z^=w
          if np.any(z^Y): del matches[i]
      replay(q,M,N,seed,[],set(),callback=chk)
      print(seed,len(matches),flush=True)
  a.out.mkdir(exist_ok=True,parents=True)
  res=dict(parent=sha256(a.parent.read_bytes()).hexdigest(),modified=sha256(a.modified.read_bytes()).hexdigest(),
           panel_inputs=len(x),sample_matches=k0,verified_matches=matches)
  res['same_site_affine']=matches.get(11499)
  (a.out/'rare_retarget.json').write_text(json.dumps(res,indent=2)+'\n')
if __name__=='__main__':
 p=ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('modified',type=Path);p.add_argument('--out',type=Path,required=True);main(p.parse_args())
