"""Rank of use vectors for mutually incomparable common-factor nodes (including upstream caches)."""
import sys,json
from pathlib import Path
from redesign import extract,Basis,bits,np

def screen(node,output):
 deps={j:set(bits(u|v))&node.keys()for j,(u,v)in node.items()};anc={}
 for j in node:anc[j]=deps[j]|set().union(*(anc[d]for d in deps[j])) if deps[j] else set()
 signatures={j:output[j] for j in node};groups={}
 for i,(k,(u,v)) in enumerate(node.items()):
  for f in {u&~1,v&~1,(u^v)&~1}:groups.setdefault(f,[]).append(k)
  for j in bits(u):
   if j in signatures:signatures[j]|=1<<(35+2*i)
  for j in bits(v):
   if j in signatures:signatures[j]|=1<<(36+2*i)
 trials=0;wins=[]
 # A dependency in an antichain of equal-factor nodes gives exact a*(sum b_i) with rank fewer products.
 for f,js in groups.items():
  if len(js)<2:continue
  for order in (js,js[::-1]):
   sel=[];b=Basis()
   for j in order:
    if any(k in anc[j]or j in anc[k]for k in sel):continue
    sel.append(j);m,ok=b.add(signatures[j]);trials+=1
    if not ok:wins.append(dict(common=f,nodes=sel[:],relation=list(bits(m))))
 return dict(bank_products=len(node),shared_factor_groups=sum(len(v)>1 for v in groups.values()),rank_insertions=trials,dependent_groups=wins)
if __name__=='__main__':
 p=Path(sys.argv[1]);W=np.load(p/'submission.npz')['angle_words'];r=[]
 for k in range(15):
  _,node,out,_,_=extract(p,W,k);row=screen(node,out);row['bank']=k;r.append(row);print(row,flush=True)
 Path('polar_group_receipt.json').write_text(json.dumps(r,indent=2)+'\n')
