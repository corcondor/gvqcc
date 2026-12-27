# SPDX-License-Identifier: Apache-2.0
from stream import ls,prods,prodout,outs,features,val
import itertools,hashlib,json
from pathlib import Path
P=Path(__file__).parent
qmap={i:i if i<12 else i-1 for i in list(range(12))+list(range(13,19))}
lines=[]
for r,ws in enumerate([range(6),range(6,12)]):
    for w in ws:lines.append(f'APPEND_TO_REGISTER q{w} r{r}')
    lines.append(f'REGISTER r{r} "'+('source' if r==0 else 'dirty_targets')+'"')
header=len(lines)
def emit(op,*ws,guard=None):
    lines.append(op+''.join(f' q{w}' for w in ws)+(f' if b{guard}' if guard is not None else ''))
def rewrite(line,guard_shift=0):
    t=line.split();p=[]
    for x in t:
        if x.startswith('q'):p.append('q'+str(qmap[int(x[1:])]))
        elif x.startswith('b'):p.append('b'+str(int(x[1:])+guard_shift))
        else:p.append(x)
    lines.append(' '.join(p))
for line in ls[15:66]:rewrite(line)
def prep(ws,a,b):
    n=len(ws);assert a and b and a!=b
    p,q=next((p,q) for p in range(n) for q in range(p+1,n) if (((a>>p&1)&(b>>q&1))^((a>>q&1)&(b>>p&1))))
    rows=[1<<j for j in range(n)];rows[p]=a;rows[q]=b;ops=[]
    for j in range(n):
        k=next(k for k in range(j,n) if rows[k]>>j&1)
        if k!=j:rows[k],rows[j]=rows[j],rows[k];ops.append(('SWAP',ws[k],ws[j]))
        for k in range(n):
            if k!=j and rows[k]>>j&1:rows[k]^=rows[j];ops.append(('CX',ws[j],ws[k]))
    assert rows==[1<<j for j in range(n)]
    for o in reversed(ops):emit(*o)
    return ws[p],ws[q],ops
def product(ws,a,b,target):
    p,q,ops=prep(ws,a,b);emit('CCX',p,q,target)
    for o in ops:emit(*o)
def fn(d,n):
    a,b,c=(n>>i&1 for i in range(3))
    z=[a^b^c^(b&c),(a&b)^c,b^c^(a&c)]
    return sum(z[i] for i in range(3) if d>>i&1)&1
def lin(a,n):return (a&n).bit_count()&1
def gen_dir(d,w):
    a,b,l=next((a,b,l) for a in range(1,8) for b in range(a+1,8) for l in range(8) if all(fn(d,n)==((lin(a,n)&lin(b,n))^lin(l,n)) for n in range(8)))
    for i in range(3):
        if l>>i&1:emit('CX',12+i,w)
    product([12,13,14],a,b,w)
    return [a,b,l]
def mask_to_chart(mask,shared,move):
    upper=mask>>9&7
    k=next(k for k in range(4) if ((shared if k&1 else 0)^(move if k&2 else 0))==upper)
    return (mask&511)|(k<<9)
ws=list(range(6))+list(range(12,17))
for i,t in enumerate(outs):
    for k in range(9):
        if t>>k&1:emit('CX',ws[k],6+i)
shared=6;move=1;g=[gen_dir(shared,15),gen_dir(move,16)]
assigned=set()
for stage,new in enumerate([1,2,3]):
    if stage:
        g.append(gen_dir(move^new,16));move=new
    plane={0,shared,move,shared^move}
    for d in ([1] if stage==0 else [2,4] if stage==1 else []):
        a=mask_to_chart(d<<9,shared,move)
        for i,t in enumerate(outs):
            if t & (d<<9):
                for k in range(9,11):
                    if a>>k&1:emit('CX',ws[k],6+i)
    for j,((a,b),c) in enumerate(zip(prods,prodout)):
        if j in assigned or a>>9&7 not in plane or b>>9&7 not in plane:continue
        a=mask_to_chart(a,shared,move);b=mask_to_chart(b,shared,move)
        pivot=next(i for i in range(6) if c>>i&1);q=6+pivot
        others=[6+i for i in range(6) if i!=pivot and c>>i&1]
        for i in others:emit('CX',q,i)
        product(ws,a,b,q)
        for i in reversed(others):emit('CX',q,i)
        assigned.add(j)
assert assigned==set(range(10))
for coin,d,w in [(0,shared,15),(1,move,16)]:
    lines.append(f'HMR q{w} b{coin}')
    v=[fn(d,n) for n in range(8)]
    for i in range(3):
        for m in range(8):
            if m>>i&1:v[m]^=v[m^(1<<i)]
    for m,z in enumerate(v):
        if z:
            wires=[12+i for i in range(3) if m>>i&1]
            assert len(wires)<=2
            emit(['NEG','Z','CZ'][len(wires)],*wires,guard=coin)
for line in ls[355:]:rewrite(line,-1)
out='\n'.join(lines)+'\n';(P/'inverse17.kmx').write_text(out)
assert hashlib.sha256(out.encode()).hexdigest()=='535b71b6955f27ee7306dc93f94e0e9739924562f97c763b8c6fc68217c5d548'
print('generation',g,'paid',sum(l.startswith('CCX ') for l in lines),'hmr',sum(l.startswith('HMR ') for l in lines),'ops',len(lines)-header,'sha',hashlib.sha256(out.encode()).hexdigest())
