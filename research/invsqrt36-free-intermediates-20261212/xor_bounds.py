"""Screen the XOR-second data spaces before the final overwrite.
Usage: PYTHONPATH=reverse python xor_bounds.py base/witness.json
"""
from screen import *
import sibling as S
from xor_second import trace
from contextlib import redirect_stdout
import io

def run():
    result=[];ct=Counter();done=Counter()
    for i,p in enumerate(json.loads(Path("xor_second.json").read_text())):
        U=trace(p)
        Z=[U[k] for k in (14,16,18)]
        assert all(solve(basis(U)[0],u) is not None for u in Y0)
        assert len(basis(U)[0])==22
        info={};b=screen(Z,I,info)
        ct[b,tuple(info['dims'])]+=1
        log=io.StringIO()
        if b!=2.125:
            for k in (14,16,18):S.B[k]=U[k]
            with redirect_stdout(log):
                try:b=S.solve(I+[14,16,18],2.125)
                except AssertionError as e:
                    if str(e)=='no path within budget':b='>2.125'
                    else:b='unresolved'
        done[b]+=1
        if b!=2.125:print(i,b,flush=True)
        result.append(dict(index=i,lower=b,detail=info,search=log.getvalue()))
    print('coarse',ct)
    print('refined',done)
    Path('xor_bounds.json').write_text(json.dumps(result)+'\n')

if __name__=='__main__':run()
