"""Re-solve for the two parallel terms, the 4-wire schedule and its phase cleanup."""
from pathlib import Path
from tempfile import TemporaryDirectory
import json,sys,subprocess
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(ROOT/'windows'))
from search import span
def run(cmd, data):
    return subprocess.run(cmd, input=data,text=True,stdout=subprocess.PIPE,check=True).stdout
with TemporaryDirectory() as tmp:
    for prog in ['residual','hold']:
        subprocess.run(['g++','-std=c++20','-O3',str(HERE/(prog+'.cpp')),'-o',tmp+'/'+prog],check=True)
    seed=next(x for x in (HERE/'first.txt').read_text().splitlines() if x.startswith('64 '))
    matches=run([tmp+'/residual'],seed+'\n').splitlines()
    row=(ROOT/'windows/d64').read_text().strip()
    assert row in matches
    print('d=64, parallel residual solutions:',len(matches))
    candidates=run([sys.executable,str(ROOT/'windows/search.py'),'--plans',tmp+'/plans'],row+'\n')
    plans=[json.loads(l) for l in Path(tmp+'/plans').read_text().splitlines()]
    print('Fixed residual pair:',len(plans),'terminal spaces and',len(candidates.splitlines()),'ordered cleanup candidates')
    mask=run([tmp+'/hold'],candidates)
    assert mask.strip()==(HERE/'terminal_plan.txt').read_text().strip()
    h=mask.split()
    V=list(map(int,h[16:19])); chosen=next(p for p in plans if p['final'][0]==V)
    chosen['cleanup']=[1.25,[span(V)[int(i)] for i in h[8:11]],list(map(int,h[:2])),list(map(int,h[2:4]))]
    assert chosen==json.loads((ROOT/'plan.json').read_text())
    assert run([sys.executable,str(HERE/'phase.py')],mask)==(HERE/'terminal_phases.txt').read_text()
    print('PASS. Recovered plan.json including both recomputations and verified the phase equations.')
