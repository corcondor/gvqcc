"""Check modified transition targets against the actual A9G3 product spans."""
import json
from pathlib import Path
import sys
import numpy as np
from transitions import stream, ops

def add(b,x):
    while x:
        p=x.bit_length()-1
        if p not in b:
            b[p]=x
            return 1
        x^=b[p]
    return 0

def bitmap(x):
    return int.from_bytes(np.packbits(x,bitorder='little').tobytes(),'little')

def test(folder,k,table):
    n=table.shape[0]
    both=np.vstack((table[:,k],table[:,k+1]))
    addr=np.arange(n*2)%n
    a=[bitmap((addr>>i)&1) for i in range(11)]
    u=[bitmap((both[:,j//7]>>(j%7))&1) for j in range(35)]
    mask=(1<<n)-1
    target=[(x>>n)|((x&mask)<<n) for x in u]
    vals=[(1<<(n*2))-1]+a+u
    q=vals[1:]+[0]*82
    symbols=[1<<(i+1) for i in range(46)]+[0]*82
    used=0
    for op,c in ops(folder/f'angle_k_{k}.kmb'):
        i=c[0]
        if op=='HMR':
            q[i]=symbols[i]=0
        elif op=='X':
            q[i]^=vals[0];symbols[i]^=1
        elif op=='CX':
            q[c[1]]^=q[i];symbols[c[1]]^=symbols[i]
        elif op=='CCX':
            _,j,t=c
            used|=symbols[i]|symbols[j]
            symbols[t]^=1<<len(vals)
            vals.append(q[i]&q[j])
            q[t]^=vals[-1]
        else:
            raise ValueError(op)
    pre=[v for i,v in enumerate(vals) if i<47 or used>>i&1]
    tail=len(vals)-len(pre)
    B={}
    for v in pre:add(B,v)
    def gap():
        b=B.copy()
        return sum(add(b,v) for v in target)
    a=gap()
    for v in vals:add(B,v)
    b=gap()
    for i,v in enumerate(pre):
        for w in pre[:i]:
            add(B,v&w)
    c=gap()
    return dict(bank=k,paid=len(vals)-47,terminal=tail,before_terminal=a,
                after_existing=b,after_quadratic=c)

def run(folder):
    words=np.load(folder/'submission.npz')['angle_words']
    cases=json.loads(Path(__file__).with_name('banks.json').read_text())['records']
    base=stream(words)
    root=[test(folder,k,base) for k in range(15)]
    assert all(r['after_existing']==0 for r in root)
    memo={}
    tests=[]
    for i,r in enumerate(cases):
        w=words.copy()
        for a,c,d in r['changes']:
            w[a,c]=(w[a,c]+d)%128
        t=stream(w)
        results=[]
        for k in r['affected_banks']:
            key=k,t[:,k:k+2].tobytes()
            if key not in memo:memo[key]=test(folder,k,t)
            results.append(memo[key])
        tests.append(dict(case=i,rows=results))
    return dict(baseline=root,cases=tests)
if __name__=='__main__':
    print(json.dumps(run(Path(sys.argv[1])),indent=2))

