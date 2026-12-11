"""Reproduce the winning partition with its frozen LP start point."""
from grow import *
from pick import select,words
original=json.loads(Path('runs/plan.json').read_text())
seed=original['grow_seed']
source=original['source']
a,b=masks(source['h'],source['m']-.0018)
p,n=words[a],words[b]
assert len(p)==74 and len(n)==436622
groups=grow(p,n,4,1350,1,seed)[0]
assert groups.tolist()==original['groups']
blocks,pred=refine(words,p,n,groups)
assert json.loads(json.dumps(blocks))==original['blocks']
assert np.all(pred[a]!=A[a,27]) and np.all(pred[b]==A[b,27])
candidate=select({'blocks':blocks})
assert candidate['flips']==6092 and abs(candidate['margin']-original['margin'])<1e-5
print('OK: four groups, 74 required inputs, 6092 flips, LP margin',candidate['margin'])
