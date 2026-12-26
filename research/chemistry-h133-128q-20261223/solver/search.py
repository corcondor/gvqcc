"""Regrow the desired target, with optional restart from a certified prefix."""
from pathlib import Path
import json,sys,os
from inner import bs,add,red,rank
import core,best,rise,opt,factor
def grow(k,first,output):
    d=json.loads((Path(__file__).resolve().parent/'certs'/f'angle_k_{k}.json').read_text())
    U=d['U81_199']+[d[name+'_199'] for name in ('p1','p2','p3')]
    C=[d[key][i]for i in d['first_gates'] for key in ('hu_199','hv_199')]+d['partial_controls']
    B=bs(U);T=U+[v for v in C if add(B,v)[0]]
    assert len(T)==91 and 69<=first<=91
    rows=d['rows']
    def test(pair):
        a,b=pair
        assert rank(U+[a,b])==len(U)
        assert rank(U+[a&b])==len(U)+1 and not red(B,a&b)[0]
        U.append(a&b)
    d.pop('stream');d.pop('sha256');d.pop('sparse',None)
    witness=d.pop('stage3')
    prefix=witness[:first-len(U)]
    checkpoint=output.with_suffix('.pairs')
    if checkpoint.exists():
        y=json.loads(checkpoint.read_text())
        if y[:len(prefix)]!=prefix:raise ValueError('inconsistent checkpoint')
        prefix=y
    for pair in prefix:test(pair)
    while len(U)<91:
        n=len(U)
        cut={1:77,5:77,7:74,11:78}[k]
        hit=None
        if n>=87:pass
        elif n>=cut:
            for r in range(6):
                hit=best.factor_grouped(U,T,U,3841000+k*1000+n+93217*r,rows)
                if hit:break
        else:
            mid=(k,n) in {(5,76),(11,77)}
            seed=(3226000 if mid else 924000)+k*1000+n
            if mid or n<76:
                hit=(rise if mid else core).factor_grouped(U,T,U,seed,rows)
            if not hit and n>70:
                hit=opt.factor_grouped(U,T,U,seed,rows)
        if not hit:hit=factor.factor(U,T,U,825000+k*1000+n,rows=rows,nr=len(rows))
        test(hit)
        prefix.append(list(hit))
        tmp=checkpoint.with_suffix('.pending')
        tmp.write_text(json.dumps(prefix));os.replace(tmp,checkpoint)
        print(f'{k}  rank={len(U)}  matches_certificate={prefix[-1]==witness[len(prefix)-1]}',flush=True)
    d['stage3']=prefix
    with output.open('x') as f:json.dump(d,f)
if __name__=='__main__':
    if len(sys.argv)!=4:raise SystemExit('python -B search.py BANK FIRST_RANK OUTPUT.json')
    grow(int(sys.argv[1]),int(sys.argv[2]),Path(sys.argv[3]))
