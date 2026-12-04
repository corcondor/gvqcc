"""Rebuild the selected 15 banks and NPZ from the pinned parent and measured coefficients."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
from native_kmb import NativeKMB,Op

def sha(data):
    return hashlib.sha256(data).hexdigest()

def execute(parent,out,variant,emit_seed=False):
    here=Path(__file__).resolve().parent
    pins=json.loads((here/'pins.json').read_text())
    recipe=json.loads((here/'recipe.json').read_text())
    out.mkdir(parents=True,exist_ok=False)
    for name in pins['parent']:
        original=(parent/name).read_bytes()
        if sha(original)!=pins['parent'][name]:raise ValueError('parent pin mismatch: '+name)
        if name=='submission.npz':
            z=dict(np.load(parent/name));co=np.load(here/(variant+'_coefficients.npz'))
            initial=dict(z)
            z['angle_words'][630]=recipe['words'][0];z['W']=co['W'];z['H2_I']=co['H2_I']
            # The official reconstructed all U rows from angles (the original
            # parent stored float32 trainer U, so rebuild all, as the fit did).
            from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
            rebuilt=reconstruct_u_vectors(z['angle_words'][76:]/64,z['tree_edges'])
            z['U']=rebuilt.reshape(z['U'].shape)
            if emit_seed:np.savez_compressed(out/'seed630.npz',**dict(initial,angle_words=z['angle_words'],U=z['U']))
            np.savez_compressed(out/name,**z);data=(out/name).read_bytes()
        else:
            bank=int(name.split('_')[-1].split('.')[0])
            if bank==12:
                part=recipe['patches'][0];circuit=NativeKMB.parse(original);i=part['index'];target=part['wires'][1]
                if circuit.ops[i]!=Op(49,tuple(part['wires'])):raise ValueError('unexpected multiply')
                controls=part['db'];g=[]
                for j in range(129):
                    if (controls>>j)&1:g.append(Op(17,(target,))if j==128 else Op(33,(j,target)))
                circuit.ops[i:i+1]=g+[circuit.ops[i]]+list(reversed(g));data=circuit.to_bytes()
            else:data=original
            (out/name).write_bytes(data)
        if sha(data)!=pins[variant][name]:raise ValueError('rebuilt pin mismatch: '+name)
    print(f'{variant}: all 16 SHA-256 pins reproduced')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('output',type=Path);p.add_argument('--variant',choices=['raw','gauge'],default='gauge');p.add_argument('--emit-seed',action='store_true');a=p.parse_args();execute(a.parent,a.output,a.variant,a.emit_seed)
