"""Compare the reference, shuffled, periodic, grouped and ternary options at 5.4."""
import json,sys
from sweep import PARENT,GROUP,PERIOD,SEED,layouts,skips,search
from build import build
from compare import examine
from tree34 import correct
from pathlib import Path
from followup import BEST

def match():
    for name,rad in [('base',PARENT),('per',PERIOD),('grp',GROUP),('alltri',SEED),('order',BEST)]:
        path=Path('cache/'+name+'.build.json')
        case=[rad,skips(rad),'233','3','0']
        if not path.exists():
            build('cache/'+name,case)
        info=json.loads(path.read_text())
        assert info['case']==case
        tbl='cache/'+info['fit']['table_sha']+'.tbl'
        table,p=correct(tbl,'cache/'+name+'.kmb',5.4)
        tag=name+'_5.4'
        file=Path('cache/'+tag+'.plan.json')
        file.write_text(json.dumps(p,indent=2)+'\n')
        print(tag,p['summary'],flush=True)
        examine(tag+'_fold')

if __name__=='__main__':
    if sys.argv[1]=='compare':
        match()
    elif sys.argv[1]=='orders67':
        search('orders67',[(r,skips(r),'233',3,0) for r in layouts(6,7)])
    else:
        sys.exit('Expected compare or orders67')
