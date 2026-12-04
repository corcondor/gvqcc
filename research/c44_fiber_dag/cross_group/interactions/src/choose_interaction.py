import json,itertools,sys
from pathlib import Path
import numpy as np
base=np.load(sys.argv[1])['angle_words'].astype(np.uint8);root=Path(sys.argv[2]);tabs={}
for d in range(1,5):
    a=np.load(root/f'moebius{d}'/'cases.npz');tabs[d]={tuple(map(int,ix)):int.from_bytes(w.tobytes(),'little') for ix,w in zip(a['choices'],a['words'])}
p=json.loads((root/'moebius4'/'patches.json').read_text());s=np.load(root/'moebius4'/'maps.npz');words=s['words'];rows=s['rows'];rank=json.loads((root/'moebius4'/'rank.json').read_text())['top']
ix_by_word={(int(r),w.tobytes()):j for j,(r,w) in enumerate(zip(rows,words))};info={t['id']:t for t in rank}
hits=[];all_count=0
for ix,val in tabs[4].items():
    row=p[ix[0]]['rows'][0];c=val^int.from_bytes(base[row].tobytes(),'little')
    for d in [1,2,3]:
        for t in itertools.combinations(ix,d):c^=tabs[d][t]
    if not c:continue
    all_count+=1;j=ix_by_word.get((row,val.to_bytes(75,'little')))
    if j is None or j not in info:continue
    hits.append(dict(**info[j],slots=ix,mixed=[v for v in c.to_bytes(75,'little')]))
hits.sort(key=lambda x:x['projected_e2']);print(all_count,len(hits),[(h['row'],h['projected_e2'])for h in hits[:4]])
if not hits:
    spec=json.loads((root/'mobius.json').read_text())[-1]['example'];ix=tuple(spec['keys']);row=spec['row'];j=ix_by_word[row,tabs[4][ix].to_bytes(75,'little')];hits=[dict(id=j,row=row,slots=ix,projected_e2=None)]
h=hits[0];ix=h['slots'];row=h['row'];ps=[p[i]for i in ix];r=dict(id=h['id'],bank=ps[0]['bank'],rows=[row],group=(row-76)//127,patches=ps,words=[words[h['id']].tolist()])
(root/'quartic_choice.json').write_text(json.dumps(dict(highest_order_physical=all_count,floor_pass_recipes=len([z for z in hits if z['projected_e2'] is not None]),top=hits[:20]),indent=2))
(root/'quartic_recipe.json').write_text(json.dumps([r],indent=2))
