"""Training screens only. A fixed chart is never assumed universal."""
from direct_native import fixtures,stress_fixtures,mul,power,chart
from pathlib import Path
import json
def tr(p,a):
 v=p[:35]+[1]
 for sh in [1,2,4,8,16,32]:
  k=power(a,sh)
  for j in range(36):
   if j&sh:v[j^sh]^=mul(k,v[j])
 return v
def find():
 sets=[fixtures(128),stress_fixtures(128)]
 out={}
 for a in (*range(1,33),64,128,256,512,1024,2048):
  vec=[[i for i,t in enumerate(cases) if not chart(tr(t[0],a))[0]] for cases in sets]
  out[a]=vec;print(a,list(map(len,vec)),flush=True)
  if not any(vec):break
 Path(__file__).with_name('choose.json').write_text(json.dumps(out,indent=1))
if __name__=='__main__':find()
