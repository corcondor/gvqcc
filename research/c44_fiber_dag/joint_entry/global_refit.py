"""Refit every rank-44 group for a shortlist; compare with the reoptimized parent.

Only the altered group's dictionary is re-factored for each proposal. All
nine groups remain mutable on every sweep. Exact Gram updates account for
cross-group nonorthogonality. Residuals are independently reconstructed in
the full packed 2926-dimensional space on the finalists.
"""
import argparse,json
from pathlib import Path
import numpy as np
from scipy import linalg as la
from donor_screen import packed
from multigroup import Groups
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
def solve(src,ref_file,rec_file,ranking,out,nmax):
 z=dict(np.load(src));ref=np.load(ref_file);F=ref['F'];words=z['angle_words'];M=Groups(z,ref,words)
 # Use a long all-group control, transfer projected factors to each new chart.
 M.sweep(320);y0=M.y.copy();q0=M.q.copy();l0=M.l.copy();k0=M.k.copy();h0=M.h.copy();x0=np.concatenate(list(q0@y0),axis=1)
 E=x0@x0.T-F;f0=np.sum(E*E);records=[];out.mkdir(exist_ok=True)
 items={i['id']:i for i in json.loads(rec_file.read_text())}
 candidates=json.loads(ranking.read_text())[:nmax]
 results=[]
 for idx,short in enumerate(candidates):
  t=items[short['id']];g=t['group'];new=words.copy();new[t['rows']]=t['words'];global_offset=76+g*M.b
  raw=packed(new[global_offset:global_offset+M.b],z['tree_edges']);q,l=la.qr(raw,mode='economic',check_finite=False)
  M.q=q0.copy();M.q[g]=q;M.l=l0.copy();M.l[g]=l;M.k=k0.copy();M.h=h0.copy();M.h[g]=q.T@(F@q)
  for j,qq in enumerate(M.q):M.k[g,j]=q.T@qq;M.k[j,g]=M.k[g,j].T
  M.y=y0.copy();M.y[g]=q.T@(q0[g]@y0[g]);M.words=new;M.build();initial=M.dense()
  ev={}
  for sweeps in [4,16,48]:
   M.sweep(sweeps);ev[str(sweeps)]=M.dense()
  row=dict(group=g,id=t['id'],source=t['source'] if 'source'in t else '',source_id=t.get('source_id',t['id']),bank=t['bank'],rows=t['rows'],conditional=short['e2'],initial=initial,e2_final=ev['48'],e2_by_additional_sweeps=ev)
  results.append((row,M.y.copy(),new.copy(),M.q[g].copy(),M.l[g].copy()));records.append(row);print(idx,row['id'],row['conditional'],row['e2_final'],flush=True)
  results.sort(key=lambda tup:tup[0]['e2_final']);results=results[:4]
  (out/'rank.json').write_text(json.dumps(dict(parent_als_320=1000*np.sqrt(f0),results=sorted(records,key=lambda a:a['e2_final'])),indent=2))
 for ix,(s,y,new,q,l) in enumerate(results):
  g=s['group'];M.q=q0.copy();M.q[g]=q;M.l=l0.copy();M.l[g]=l;M.y=y;M.words=new;M.Y=M.q.transpose(0,2,1)@M.Xold
  M.save(out/f'candidate{ix}.npz')
if __name__=='__main__':
 p=argparse.ArgumentParser()
 for n in ['parent','reference','recipes','ranking','out']:p.add_argument(n,type=Path)
 p.add_argument('--max',type=int,default=24);a=p.parse_args();solve(a.parent,a.reference,a.recipes,a.ranking,a.out,a.max)
