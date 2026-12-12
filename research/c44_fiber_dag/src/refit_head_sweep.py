"""Constrained refit of changed head dictionaries from the 20.547834 checkpoint."""
import os,json,sys,traceback
from pathlib import Path
import numpy as np
from variational import Model
from active_release import run
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
def main(parent,reference,recipe_path,ranking,output):
 rs=json.loads(recipe_path.read_text());scores=json.loads(ranking.read_text());z=dict(np.load(parent));output.mkdir(exist_ok=True);log=[]
 for row in scores[:12]:
  id=row['id']
  if id is None:continue
  recipe=next(x for x in rs if x['id']==id);folder=output/str(id);folder.mkdir(exist_ok=True)
  words=z['angle_words'].copy();words[recipe['rows']]=recipe['words'];np.savez_compressed(folder/'init.npz',**dict(z,angle_words=words))
  m=Model(folder/'init.npz',reference)
  try:
   run(m,folder/'init.npz',19.9999999,folder,180,margin=3e-7)
  except RuntimeError as exc:log.append(dict(id=id,reason=str(exc)));continue
  d=json.loads((folder/'final.json').read_text());log.append(dict(id=id,e1=d['e1_mha'],e2=d['e2_mha'],gap=d['gap'],rows=recipe['rows'],bank=recipe['bank']))
  (output/'summary.json').write_text(json.dumps(log,indent=2))
if __name__=='__main__':main(*map(Path,sys.argv[1:6]))
