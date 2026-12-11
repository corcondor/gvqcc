"""Apply the measured trit loading order and simplify on the legal domain."""
import json,sys
from pathlib import Path
from build import build
import narrow
from fold34 import fold

def make(tag):
    data=json.loads(Path('cache/order.build.json').read_text())
    plan=json.loads(Path('cache/'+tag+'.plan.json').read_text())
    schedule=json.loads(Path('results/order_6_schedule.json').read_text())
    narrow.SCHEDULE=schedule['schedule']
    build('cache/ordered', data['case'], plan)
    details=fold('cache/ordered.kmb','cache/final.kmb')
    Path('cache/final.fold.json').write_text(json.dumps(details,indent=2)+'\n')
    print(details,flush=True)

if __name__=='__main__':
    make(sys.argv[1])
