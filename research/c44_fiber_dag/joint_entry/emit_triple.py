"""Serialize the selected three gate edits without adding a paid gate."""
import argparse,json,sys
from pathlib import Path
import numpy as np

def main(a):
    sys.path.insert(0,str(a.base));sys.path.insert(0,str(a.base/'baseline'))
    from native_kmb import NativeKMB,Op
    from verify_native_extended import verify_family
    import shutil
    source=np.load(a.family/'submission.npz')['angle_words']
    fitted=np.load(a.coefficients)['angle_words']
    recipes=json.loads(a.recipes.read_text())
    selected=[r for r in recipes if r['id']==a.id][0]
    exact=source.copy();exact[selected['rows']]=selected['words']
    if not np.array_equal(exact,fitted):raise ValueError('coefficient and word tables disagree')
    a.output.mkdir(exist_ok=True,parents=True)
    shutil.copyfile(a.coefficients,a.output/'submission.npz')
    def linear_form(mask,w,blocked):
        seq=[]
        while mask:
            bit=mask&-mask;mask^=bit;j=bit.bit_length()-1
            if j in blocked:raise ValueError('overlapping control/target')
            seq.append(Op(17,(w,)) if j==128 else Op(33,(j,w)))
        return seq
    for bank in range(15):
        file=f'angle_k_{bank}.kmb';c=NativeKMB.read(a.family/file)
        old=c.stats()['toffoli']
        for change in sorted((s for s in selected['sites'] if s['bank']==bank),key=lambda r:-r['index']):
            i=change['index'];q=change['wires'];assert c.ops[i].raw==49 and tuple(q)==c.ops[i].wires
            before=linear_form(change['da'],q[0],q)+linear_form(change['db'],q[1],q)
            correction=linear_form(change['aff'],q[2],q)
            c.ops[i:i+1]=before+[c.ops[i]]+list(reversed(before))+correction
        assert c.stats()['toffoli']==old
        (a.output/file).write_bytes(c.to_bytes())
    result=verify_family(a.output)
    if not result['pass_all'] or result['paid_toffoli_per_pass']!=3225:raise ValueError(result)
    (a.output/'exact.json').write_text(json.dumps(result,indent=2))
    (a.output/'triple.json').write_text(json.dumps(selected,indent=2))
    print({k:v for k,v in result.items() if k!='records'})
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for n in ('family','coefficients','base','recipes','output'):p.add_argument('--'+n,type=Path,required=True)
    p.add_argument('--id',type=int,required=True);main(p.parse_args())
