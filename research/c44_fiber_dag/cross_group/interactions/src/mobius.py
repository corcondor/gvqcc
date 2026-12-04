"""Evaluate the highest-order Boolean finite difference of each physical recipe."""
import itertools,json,sys
from pathlib import Path
import numpy as np
parent,dest,*folders=map(Path,sys.argv[1:])
base=np.load(parent)['angle_words'].astype(np.uint8)
patches=json.loads((folders[0]/'patches.json').read_text());tables={};result=[]
for order,folder in enumerate(folders,1):
    assert json.loads((folder/'patches.json').read_text())==patches
    data=np.load(folder/'cases.npz');keys=data['choices'];words=data['words'];vals={}
    for key,w in zip(keys,words):
        vals[tuple(map(int,key))]=int.from_bytes(w.tobytes(),'little')
    tables[order]=vals;nonzero=0;ex=None
    for key,x in vals.items():
        row=patches[key[0]]['rows'][0];coeff=x^int.from_bytes(base[row].tobytes(),'little')
        for size in range(1,order):
            for subset in itertools.combinations(key,size):coeff^=tables[size][subset]
        if coeff:
            nonzero+=1
            if ex is None:
                ex=dict(row=row,keys=list(key),sites=[[patches[k]['bank'],patches[k]['index']] for k in key],xor_by_word={str(i):b for i,b in enumerate(coeff.to_bytes(75,'little')) if b})
    result.append(dict(order=order,physical_site_combinations=len(vals),highest_order_nonzero=nonzero,example=ex))
    print(order,len(vals),nonzero,flush=True)
dest.write_text(json.dumps(result,indent=2))
