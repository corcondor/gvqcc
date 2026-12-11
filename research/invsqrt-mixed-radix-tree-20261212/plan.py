"""Evaluate a range of reserves and compile the sparse amendments for pricing."""
import hashlib,json,math,sys
from pathlib import Path
from collections import Counter
from oracle import Gates
from tree34 import correct, compile_tree
from sweep import ROOT
def plan(name, values):
    base=Path('cache/'+name)
    src=json.loads(base.with_suffix('.build.json').read_text())
    table=ROOT/(src['fit']['table_sha']+'.tbl')
    rot=src['histogram']['Z_POW']-3
    results=[]
    for m in values:
        tab,p=correct(table,base.with_suffix('.kmb'),m)
        g=Gates()
        for i in range(0,31,3):
            compile_tree(g,[31,32,33],p['trees'],tab,i)
        delta=Counter(op.split()[0] for op in g.rows)['CCX']
        meta=p['summary']
        margin=meta['min_margin_turns_after']
        est=34*(src['paid']+delta+.25+rot/4*(.56*math.log2(rot/(math.pi*margin))+5.3))
        tag=name+'_'+str(m)
        Path('cache/'+tag+'.plan.json').write_text(json.dumps(p,indent=2)+'\n')
        print(tag,meta['violations_before'],meta['chart_count'],meta['leaf_count'],delta,round(est,2),round(margin*1e12,3),flush=True)
        results.append(dict(name=name,reserve=m,delta_ccx=delta,estimated_raw_cost=round(est,2),**meta))
    Path('results/'+name+'_plans.json').write_text(json.dumps(results,indent=2)+'\n')

if __name__=='__main__':
    plan(sys.argv[1],[(float(x) if "." in x else int(x)) for x in sys.argv[2:]])
