"""Check the two top 6+7 layouts by exact minimum margin at fixed reserve."""
from pathlib import Path
from build import build
from tree34 import correct
from compare import examine
import json
import csv

def check():
    data=list(csv.DictReader(open('results/orders67_exact.csv')))
    top=max(int(r['min_margin_units']) for r in data)
    ties=[r for r in data if int(r['min_margin_units'])==top]
    for i,r in enumerate(ties):
        key=f'c{i}'
        base='cache/'+key
        build(base,[r['rad'],r['sk'],'233','3','0'])
        _,plan=correct(Path('cache')/(r['table_sha']+'.tbl'),base+'.kmb',5.4)
        Path(base+'_5.4.plan.json').write_text(json.dumps(plan,indent=2)+'\n')
        examine(key+'_5.4_fold')
if __name__=='__main__':
    check()
