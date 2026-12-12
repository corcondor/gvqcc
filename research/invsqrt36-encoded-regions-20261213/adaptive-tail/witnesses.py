"""Check the generative part of two cheap relaxed selector candidates."""
from gl2 import *
from build import check
from pathlib import Path
import json
st=sym.State();st.apply(s[:19557])
init={13:1023,17:341,28:68,29:4}
check(st,init)
assert set(init.values())==set(Z)
st.apply(s[19557:19572]);check(st,{**init,9:60,25:809,23:512})
def recipe(V):
 for b,(g,h) in families().items():
    if not set(b)<=set(span(V)):continue
    for a,c in combinations(span(b),2):
        if rref(b+(prod(a,c),))==V:
            W=rref(Z)
            result=[]
            for x,y,z in [g,h,(a,c,prod(a,c))]:
                assert x in span(W) and y in span(W) and z==prod(x,y)
                result.append(dict(inputs=W,factors=[x,y],product=z))
                W=rref(W+(z,))
            assert W==V and 512 in span(result[2]['inputs'])
            return result
 raise ValueError
data=dict(encoding='bit i-1 is the coefficient of [x < 4^i]',parent=init,levels=11,V1=recipe(F),V2=recipe(G))
Path('recipes.json').write_text(json.dumps(data,indent=2)+'\n')
