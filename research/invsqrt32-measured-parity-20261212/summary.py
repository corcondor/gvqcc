"""Summarize the LP screen, classifier plans and measured KMB gates."""
import csv, gzip, json, math
from pathlib import Path
from rank import score
from statistics import median
def table(name, labels, rows):
    with Path(name+'.csv').open('w',newline='') as file:
        w=csv.writer(file)
        w.writerow(labels.split())
        w.writerows(rows)
def save_search():
    runs=Path('runs')
    data={f.stem:json.loads(f.read_text()) for pattern in ('alt_*.json','eval_alt_*.json','polish_*.json') for f in sorted(runs.glob(pattern))}
    data['sparse']=[json.loads(l) for l in (runs/'sparse.jsonl').read_text().splitlines()]
    Path('search.json.gz').write_bytes(gzip.compress(json.dumps(data,sort_keys=True).encode(),mtime=0))
def summarize():
    data=json.loads(gzip.decompress(Path('search.json.gz').read_bytes()))
    sl=data['sparse']
    rows=[]
    for m in sorted(set(q['m'] for q in sl)):
        g=[q['n'] for q in sl if q['m']==m]
        rows.append([m,len(g),min(g),median(g),max(g)])
    table('margin_scan','margin_1e-12 seeds min_forced median_forced max_forced',rows)
    rows=[]
    for f,q in data.items():
        if not f.startswith('alt_'): continue
        h=data.get('eval_'+f)
        lens=list(map(len,q['blocks']))
        extra=sum(2*l-5.5 for l in lens)+.5*sum(2*l-9 for l in sorted(lens)[:-1])
        rows.append([f,q['source']['m'],q['forced'],q['banned'],*lens,extra,score(q),h['margin'] if h else '',h['flips'] if h else '',score(h) if h else ''])
    table('covers','id target_1e-12 must_flip must_keep c1 c2 c3 c4 expected_extra_paid estimated_delta_equiv refit_margin_1e-12 refit_flips refit_delta_equiv',sorted(rows,key=lambda r:r[9]))
    assert len(rows)==52 and len(sl)==180
    assert data['eval_alt_0.07_7_0']==json.load(open('runs/plan.json'))
    tags=['ref75','fused_1','hmr','fast','triples','four','best_1']
    rows=[]
    for key,paid in zip(tags,[0,226,176,169,164.5,97.5,89.5]):
        d=json.load(open('receipts/'+key+'.json'))
        rows.append([key,d['rotation_count'],d['num_qubits'],paid,d['toffoli_count'],d['score'],d['rotation_eps']*d['rotation_count']/math.pi,d['verified_shots'],d['circuit_sha256']])
    table('costs','variant rotations qubits expected_extra_paid mean_toffoli cost min_margin_turns verified_shots sha256',rows)
if __name__=='__main__':
    import sys
    if '--collect' in sys.argv: save_search()
    summarize()
