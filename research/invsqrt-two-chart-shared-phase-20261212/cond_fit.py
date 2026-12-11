import json
from pathlib import Path
from fit_shared import model
opt=[]
for r in (5,6,7):
 for s1 in (((1,3),(-1,7),(1,9)),((1,3),(-1,7)),((1,3),(-1,8),(-1,7)),((1,3),(-1,8))):
  for s2 in (((1,3),(-1,6)),((1,3),(-1,5),(1,6)),((1,3),(-1,6),(1,9))):
   ss=[s1,s2]
   res=[model(j,r,s,0) for j,s in zip((1,2),ss)]
   if any(x['worst']>1 or abs(x['raw_delta']).max()>=4096 for x in res):continue
   tables=[x['table'] for x in res]
   for cut in (13,12,11,10,8,0):
    vs=[model(j,r,s,cut,t) for j,s,t in zip((1,2),ss,tables)]
    ratio=max(x['worst'] for x in vs)
    if ratio<=.98:
     opt.append(dict(charts=[1,2],r=r,slopes_by_chart=ss,cut=cut,ratio=ratio,tables=tables,chart_ratios=[x['worst'] for x in vs]))
opt.sort(key=lambda x:(x['r'],-x['cut'],len(set(map(tuple,x["slopes_by_chart"][0]+x["slopes_by_chart"][1]))),x['ratio']))
for x in opt[:8]: print({k:v for k,v in x.items() if k!='tables'},flush=True)
if opt:Path('cond.json').write_text(json.dumps(opt[0],indent=2)+'\n')
