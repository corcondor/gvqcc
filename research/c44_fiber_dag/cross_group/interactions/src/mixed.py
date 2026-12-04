"""Check every subset of the selected physical interventions on its address."""
import json,sys
from pathlib import Path
import numpy as np
from verify_native_extended import parse
from repair_cache import rewrite
from native_kmb import NativeKMB

def track(row,parent,all_patches,mask):
    wires=[0]*128
    for i in range(11):wires[i]=(row>>i)&1
    path=[]
    for bank in range(15):
        km=NativeKMB.read(parent/f'angle_k_{bank}.kmb')
        chosen=[p for j,p in enumerate(all_patches) if mask>>j&1 and p['bank']==bank]
        for p in sorted(chosen,key=lambda r:-r['index']):rewrite(km,p)
        for gate in km.ops:
            q=gate.wires;op=gate.raw&127
            if op==17:wires[q[0]]^=1
            elif op==33:wires[q[1]]^=wires[q[0]]
            elif op==34:wires[q[0]],wires[q[1]]=wires[q[1]],wires[q[0]]
            elif op==49:wires[q[2]]^=wires[q[0]]&wires[q[1]]
            elif op==80:wires[q[0]]=0
        path += [sum(wires[11+7*j+b]<<b for b in range(7))for j in range(5)]
    return path
if __name__=='__main__':
    parent,recipe,out=map(Path,sys.argv[1:4]);r=json.loads(recipe.read_text());row=r['rows'][0];ps=r['patches']
    vals=np.array([track(row,parent,ps,m)for m in range(1<<len(ps))])
    np.testing.assert_array_equal(vals[-1],r['words'][0])
    delta=np.bitwise_xor.reduce(vals,axis=0)
    pairs={}
    for m in [3,5,6]:
        u=np.bitwise_xor.reduce(vals[[k for k in range(8)if k&m==k]],axis=0)
        pairs[str(m)]={str(int(j)):int(u[j])for j in np.flatnonzero(u)}
    out.write_text(json.dumps(dict(row=row,sites=[(p['bank'],p['index'])for p in ps],individual_and_joint=vals.tolist(),
        second_differences=pairs,third_difference={str(int(j)):int(delta[j])for j in np.flatnonzero(delta)}),indent=2))
