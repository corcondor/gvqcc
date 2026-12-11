"""Rebuild one of the tested circuits using its CSV row. Does not overwrite receipts."""
import sys
import csv
from hashlib import sha256
from pathlib import Path
import json
import narrow
from build import build
from fold34 import fold
from tree34 import correct

def rebuild(tag):
    case=next(r for r in csv.DictReader(open('results/circuits.csv')) if r['trial']==tag)
    settings=[case[k] for k in ('radices','skip','edge','drop','fit_mode')]
    base='cache/rebuilt_'+tag
    build(base,settings)
    meta=json.loads(Path(base+'.build.json').read_text())
    path=base+'.kmb'
    if case['reserve_1e12']:
        table=Path('cache')/(meta['fit']['table_sha']+'.tbl')
        _,plan=correct(table,path,float(case['reserve_1e12']))
        if case['reordered']=='1':
            narrow.SCHEDULE=json.loads(Path('results/order_6_schedule.json').read_text())['schedule']
        build(base+'_tree',settings,plan)
        path=base+'_tree.kmb'
    if case['folded']=='1':
        out=base+'_fold.kmb'
        fold(path,out)
        path=out
    assert sha256(Path(path).read_bytes()).hexdigest()==case['sha256']
    print('byte-identical',path)
if __name__=='__main__':
    rebuild(sys.argv[1])
