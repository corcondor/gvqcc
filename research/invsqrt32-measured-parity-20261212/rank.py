from pathlib import Path
from math import log2
import json
def score(q):
    lens=list(map(len,q['blocks']))
    if min(lens)<9: return 10000
    # Forward cost from triples.py is 2n - 5.5. Sign 2n - 9
    extra=sum(2*l-5.5 for l in lens)+.5*sum(2*l-9 for l in sorted(lens)[:-1])
    m=q.get('margin',q['source']['m'])
    return extra+4.48*log2(1.02306/m)
def rank(pattern='alt'):
    return sorted((score(q),f.name,list(map(len,q['blocks']))) for f in Path('runs').glob(pattern+'_*.json') for q in [json.load(f.open())])
if __name__=='__main__':
 print(len(rank()))
 for row in rank()[:8]:print(row)
