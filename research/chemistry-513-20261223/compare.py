"""Independent cut ranks and late erasure closure on the adopted certificates."""
from pathlib import Path
import json
from emitter.inner import *
from emitter.rebuild import preparekill
BASE=Path(__file__).resolve().parent
def audit(k):
    d=json.loads((BASE/'cert'/f'angle_k_{k}.json').read_text())
    def lift(v):return sum(1<<a for b in ids(v)for a in d['rows'][b].values())
    def order(gs):return [v for g in gs for v in controls[g]]
    f=[lift(w)for w in d['fix14_199']]+addresses[4:7]
    p1,p2,p3=[lift(d[f'p{i}_199'])for i in range(1,4)]
    x,y,z=addresses[4],addresses[5]^p2,addresses[6]^p3
    assert p1==addresses[10]&(f[0]^f[9]) and p2==addresses[5]&p1 and p3==addresses[6]&p1
    lows=[x,y,z,x&y,x&z,y&z,x&y&z]
    pts=[sum(1<<a for row in d['rows'] for b,a in row.items() if int(b) and (w>>(int(b)-1))&1) for w in range(128)]
    controls=[(lift(u)^pts[s],lift(v)^pts[t])for u,v,(s,t,_) in zip(d['hu_199'],d['hv_199'],d['gates'])]
    base=[lift(u) for u in d['U81_199']]
    assert rank(base)==67
    seq=d['ord_full']
    start=base+order(seq[:32])+[lift(d['partial_controls'][0])]+[p1,p2,p3]+lows
    assert rank(start)==98
    trace=[]
    for i in range(32,54):
        left=start+order(seq[32:i+1])
        right=f+[p1]+order(seq[i:])
        whole=rank(left+right)
        assert whole==142
        trace.append(rank(left)+rank(right)-whole)
    assert max(trace)<=99
    outputs=[a|(b<<N) for j,(a,b)in enumerate(zip(word(k),word(k-1))) if j%7<6]
    def closure(retain):
        terminal=f+order(seq[54:])+([p1] if retain else [])
        assert rank(terminal)==len(terminal)
        vv=[a|(a<<N)for a in terminal]
        vv=vv[:17]+outputs+vv[17:]
        try:preparekill(vv,47)
        except AssertionError as err:
            if 'quadratic closure stopped' not in str(err):raise
            return str(err)
        return 'PASS '+str(len(vv))
    result={'bank':k,'mixed':len(controls),'start':rank(start),'candidate_trial':d['trial'],
            'tail_count':len(seq[54:]),'five_link_support':len(d['tail']),
            'cut_ranks':trace,'early_p1_removal':closure(False),'retained_p1':closure(True)}
    assert result['retained_p1'].startswith('PASS')
    return result
if __name__=='__main__':print(json.dumps([audit(k) for k in (1,5,7,11)],indent=2))
