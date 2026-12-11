"""Rebuild a variant, optionally apply a corrective tree and/or domain fold."""
import json,sys,subprocess,os,hashlib,math
from pathlib import Path
from build import build
from fold34 import fold
from concurrent.futures import ProcessPoolExecutor

def examine(name):
    stem='cache/'+name
    base=stem.split('_')[0]
    parts=name.split('_')
    info=json.loads(Path(base+'.build.json').read_text())
    raw=base
    estimate=None
    if len(parts)>1 and parts[1]!='fold':
        raw=base+'_'+parts[1]
        plan=json.loads(Path(raw+'.plan.json').read_text())
        estimate=plan['summary']['min_margin_turns_after']
        build(raw,info['case'],plan)
    if parts[-1]=='fold':
        out=fold(raw+'.kmb',stem+'.kmb')
        Path(stem+'.fold.json').write_text(json.dumps(out,indent=2)+'\n')
        if estimate:
            import kickmix as km
            from fractions import Fraction
            ph=[Fraction(x.split()[2]) for x in str(km.Circuit.from_file(stem+'.kmb')).splitlines() if x.startswith('Z_POW ')]
            t=sum((4*x).denominator==1 and (2*x).denominator!=1 for x in ph)
            r=sum((4*x).denominator!=1 for x in ph)
            score=34*(out['paid']+(t+r*(.56*math.log2(r/(math.pi*estimate))+5.3))/4)
            print(name,'expected',out['paid'],r,t,score,flush=True)
    return name

if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=int(os.getenv('JOBS','4'))) as pool:
        list(pool.map(examine,sys.argv[1:]))
