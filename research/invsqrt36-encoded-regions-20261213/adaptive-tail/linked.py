"""Control-feasible, non-parent selector candidates. Cost of extra threshold syntheses."""
from bench import *
import json,sys
S=json.load(open('codes.json'))['states']
Vv=[tuple(k['V'][1:]) for k in S if k['low_map_feasible'] and not k['contains_q9']]
for n in (1,2):
 for v in Vv:
    old=D[:];D.extend(v);down.cache_clear();ff.cache_clear()
    print(n,v,ff(v,n)[0],ff.cache_info().misses,flush=True)
    D[:]=old
