"""Exact beam search of interacting group-supported history-code changes."""
import argparse,itertools,json,sys
from pathlib import Path
import numpy as np
from scipy import linalg as la
from donor_screen import packed
def search(src,ref,singles,output):
 z=dict(np.load(src));F=np.load(ref)['F'];old=z['angle_words'];edges=z['tree_edges'];w=z['W'];r,b,c=w.shape
 p=packed(old,edges);D=p[:,76:].reshape(len(p),r,b).transpose(1,0,2);xx=np.concatenate(list(D@w),axis=1)
 E=xx@xx.T-F;f0=np.sum(E*E);a=np.zeros((r*b,r*c))
 for g in range(r):a[g*b:(g+1)*b,g*c:(g+1)*c]=w[g]
 B=xx@a.T;EB=E@B
 modes=json.loads(singles.read_text())['top']
 # Cache exact projector changes for mixed paths. Frame changes on different
 # addresses do not require another reconstruction of Givens vectors.
 cache={};cached={}
 def measure(sel):
  edits={}
  for idx in sel:
   m=modes[idx];cols=np.arange(5*m['begin']+m['lane'],5*m['end'],5)
   for row in m['rows']:
    if row not in edits:edits[row]=old[row].copy()
    edits[row][cols]^=1<<m['pb']
  keys=[(row,word.tobytes())for row,word in sorted(edits.items()) if not np.array_equal(old[row],word)]
  key=tuple(keys)
  if key in cached:return cached[key]
  missing=[(j,z) for j,z in keys if (j,z) not in cache]
  if missing:
   ids=[j for j,_ in missing]
   delta=packed(np.array([edits[j] for j in ids]),edges)-p[:,ids]
   red=E@delta
   for k,z in enumerate(missing):cache[z]=(delta[:,k].copy(),red[:,k].copy())
  if not keys:return 1000*np.sqrt(f0)
  ids=np.array([i-76 for i,_ in keys]);diff,rd=map(np.column_stack,zip(*(cache[z]for z in keys)))
  cc=a[ids]@a[ids].T;t=B[:,ids];dm=diff.T@diff;mm=diff.T@t;aa=dm@cc
  df=4*np.sum(diff*EB[:,ids])+2*np.sum(cc*(diff.T@rd))+2*np.sum(dm*(t.T@t))+2*np.sum(mm*mm.T)+4*np.sum(mm.T*aa)+np.sum(aa*aa.T)
  val=float(1000*np.sqrt(f0+df));cached[key]=val;return val
 # Beam includes mixed terms, including intermediate points worse than parent.
 candidates=[];queue=[];records=[]
 for step in [1,2,3,4]:
  groups=[()] if step==1 else queue
  seen=set()
  for pre in groups:
   for i in range(len(modes)):
    if i in pre:continue
    ids=tuple(sorted(pre+(i,)))
    if ids in seen:continue
    seen.add(ids);s=measure(ids);candidates.append((s,ids))
  candidates.sort();queue=[ids for _,ids in candidates[:32]]
  records.append(dict(depth=step,checked=len(candidates),top=[dict(e2=v,indices=ids) for v,ids in candidates[:8]]))
  print(step,len(candidates),candidates[0],flush=True);candidates=[]
 best=min((v['e2'],v['indices']) for ep in records for v in ep['top'])
 res=dict(base=float(1000*np.sqrt(f0)),unique_word_tables=len(cached),steps=records,best=dict(e2=best[0],modes=[modes[i] for i in best[1]]))
 output.write_text(json.dumps(res,indent=2))
if __name__=='__main__':search(*map(Path,sys.argv[1:5]))
