"""Full native KMB family rebuild from the stable chart and independently replay.
Not a reduction in paid unless measured as such; no submission.
"""
from quotient_search import *
import shutil

def main(out):
 out.mkdir(parents=True,exist_ok=True);shutil.copy2(P/'submission.npz',out/'submission.npz');rows=[]
 for k in range(15):
  p=P/f'angle_k_{k}.kmb';dest=out/p.name;shutil.copy2(p,dest)
  if k not in (2,3,4,6,8,9,10,12,13,14):continue
  c,cut,end,entry,ps,exit,ds,D,I,cb,terms,cand,E,ext,s,ov=run(k);old=c.stats();tail=compile_tail(entry,exit,E,[(a,b)for _,a,b,p in ps]);c.ops=c.ops[:cut]+tail+c.ops[end:];dest.write_bytes(c.to_bytes());st=NativeKMB.read(dest).stats();rows.append(dict(bank=k,parent=old,new=st,old_tail=end-cut,new_tail=len(tail),sha256=hashlib.sha256(dest.read_bytes()).hexdigest()));print(rows[-1],flush=True)
 (out/'rebuild_receipt.json').write_text(json.dumps(rows,indent=2)+'\n')
if __name__=='__main__':main(Path(sys.argv[1]))
