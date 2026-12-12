import argparse,json
from pathlib import Path
from history_transport import emit
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('ranking',type=Path);p.add_argument('output',type=Path);p.add_argument('--rank',type=int,default=0);a=p.parse_args();r=json.loads(a.ranking.read_text())['top'][a.rank];m=sum(1<<j for j in r['rows']);recipe=(r['group'],m,r['lane']*7+r['pb']);gates={r['begin']:[recipe]}
 if r['end']<15:gates[r['end']]=[recipe]
 emit(a.parent,a.output,gates);(a.output/'recipe.json').write_text(json.dumps(r,indent=2))
