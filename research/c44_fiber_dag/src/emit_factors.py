"""Serialize joint gate-control and output changes into the complete KMB family."""
import argparse,json,shutil,sys
from pathlib import Path
import numpy as np

def main():
    p=argparse.ArgumentParser()
    for name in ('family','base','candidates','coefficients','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--ids',type=int,nargs='+',required=True);a=p.parse_args();sys.path[:0]=[str(a.base),str(a.base/'baseline')]
    from native_kmb import NativeKMB,Op
    from verify_native_extended import verify_family
    sel=[r for r in json.loads(a.candidates.read_text()) if r['id'] in a.ids]
    if len(sel)!=len(a.ids):raise ValueError('candidate ID selection ambiguous')
    original=np.load(a.family/'submission.npz')['angle_words'];expected=original.copy();occupied=set()
    for r in sel:
        if occupied.intersection(r['rows']):raise ValueError('overlapping row edits require independent joint evaluation')
        occupied.update(r['rows']);expected[r['rows']]=r['words']
    if not np.array_equal(np.load(a.coefficients)['angle_words'],expected):raise ValueError('coefficient file uses a different angle chart')
    a.output.mkdir(exist_ok=True,parents=True);shutil.copyfile(a.coefficients,a.output/'submission.npz')
    def gates(tag,target,exclude):
        out=[]
        for j in range(129):
            if tag>>j&1:
                if j in exclude:raise ValueError('in-place source alias')
                out.append(Op(17,(target,)) if j==128 else Op(33,(j,target)))
        return out
    for k in range(15):
        name=f'angle_k_{k}.kmb';c=NativeKMB.read(a.family/name);before=c.stats()['toffoli']
        for r in sorted((r for r in sel if r['bank']==k),key=lambda r:-r['index']):
            i=r['index'];x,y,t=r['wires']
            assert c.ops[i].raw==49 and c.ops[i].wires==(x,y,t)
            pre=gates(r['da'],x,r['wires'])+gates(r['db'],y,r['wires'])
            corr=gates(r.get('aff',0),t,r['wires'])
            c.ops[i:i+1]=pre+c.ops[i:i+1]+list(reversed(pre))+corr
        assert c.stats()['toffoli']==before
        (a.output/name).write_bytes(c.to_bytes())
    result=verify_family(a.output)
    (a.output/'exact.json').write_text(json.dumps(result,indent=2)+'\n')
    (a.output/'rewrites.json').write_text(json.dumps(sel,indent=2)+'\n')
    print({k:v for k,v in result.items() if k!='records'})
    if not result['pass_all'] or result['paid_toffoli_per_pass']!=3225:raise SystemExit(1)
if __name__=='__main__':main()
