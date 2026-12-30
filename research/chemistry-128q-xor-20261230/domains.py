"""Check all 35 input bits for a fixed ANGLE oracle on its 1,219 addresses.
Lanes pack tag cosets. Monomials track the other 30 bits, then HMR coins.
"""
import sys, json
from pathlib import Path
import numpy as np, kickmix as km
from exact import plus, flat, sha
N=1219
C=(1<<N)-1

def run(folder,k,w):
    c=km.Circuit.from_file(str(folder/f'angle_k_{k}.kmb'))
    lane=(1<<(32*N))-1
    def repeat(x):return x*(lane//C)
    def val(v,j):
        a=np.packbits((v>>j)&1,bitorder='little').tobytes()
        return repeat(int.from_bytes(a,'little'))
    def bit(i):return {1<<i:lane}
    one=flat(lane)
    def times(a,b):
        if not a or not b:return {}
        if a==one:return b
        if b==one or a is b:return a
        d={}
        for i,u in a.items():
            for j,v in b.items():
                k=i|j
                d[k]=d.get(k,0)^(u&v)
        return {k:v for k,v in d.items() if v}
    expected_regs={'selection':list(range(11)),**{'word_'+str(i):list(range(11+7*i,18+7*i))for i in range(5)}}
    if c.num_qubits>128 or {r:[x.id for x in v]for r,v in c.register_data.items()}!=expected_regs:
        raise ValueError('unexpected hardware or register layout')
    q=[flat(val(np.arange(N),i)) for i in range(11)]
    old=w[:,5*(k-1):5*k] if k else np.zeros((N,5),dtype=int)
    delta=old^w[:,5*k:5*(k+1)]
    for j in range(5):
        q.extend(bit(6*j+b)for b in range(6))
        s=val(old[:,j],6)^val(old[:,j],5)
        offset=sum(C<<(i*N)for i in range(32)if i>>j&1)
        q.append(plus(q[-1],flat(s^offset)))
    q+=[{}for _ in range(82)]
    goal=q[:]
    for i in range(35):
        goal[11+i]=plus(q[11+i],flat(val(delta[:,i//7],i%7)))
    coins=30
    b=[{}for _ in range(c.num_bits)];phase={}
    for line in str(c).splitlines():
        op,*a=line.split()
        if op in ('REGISTER','APPEND_TO_REGISTER'):continue
        en=one
        if 'if' in a:
            en=b[int(a[-1][1:])]
            a=a[:-2]
        args=[int(t[1:])for t in a]
        if op=='HMR':
            if en!=one:raise ValueError(line)
            i,j=args;b[j]=bit(coins);coins+=1
            phase=plus(phase,times(q[i],b[j]))
            q[i]={}
        elif op=='BIT_INVERT':
            b[args[0]]=plus(b[args[0]],en)
        elif op in ('X','CX','CCX','Z','CZ','NEG'):
            diag=op in ('Z','CZ','NEG')
            for i in args if diag else args[:-1]:en=times(en,q[i])
            if diag:phase=plus(phase,en)
            else:q[args[-1]]=plus(q[args[-1]],en)
        else:raise ValueError(line)
    def union(polys):
        m=0
        for p in polys:
            for v in p.values():m|=v
        return m
    mismatch=[plus(x,y)for x,y in zip(q,goal)]
    f=union(mismatch[:46]);g=union(mismatch[46:]);p=union([phase])
    bad=f|g|p

    # Exhibit a classical counterexample with all 30 low bits and all coins zero.
    zero=0
    for r in mismatch[:46]:zero|=r.get(0,0)
    witness=None
    if zero:
        j=(zero&-zero).bit_length()-1
        def sample(z):
            return [sum(((z[11+7*a+b].get(0,0)>>j)&1)<<b for b in range(7)) for a in range(5)]
        got=sample(q);expected=sample(goal)
        addr=j%N
        x=[int(a)^int(d)for a,d in zip(expected,delta[addr])]
        witness=dict(address=addr,tag_delta=j//N,initial=x,expected=expected,actual=got,all_coins=0)
    return dict(bank=k,sha256=sha(folder/f'angle_k_{k}.kmb'),hmr=coins-30,
                valid_addresses_per_tag_shift=[N-((bad>>(N*j))&C).bit_count()for j in range(32)],
                data_failing_lanes=f.bit_count(),workspace_failing_lanes=g.bit_count(),
                phase_failing_lanes=p.bit_count(),example=witness)
if __name__=='__main__':
    folder=Path(sys.argv[1])
    w=np.load(folder/'submission.npz',allow_pickle=False)['angle_words']
    if w.shape!=(N,75) or w.min()<0 or w.max()>127:raise ValueError('shape or range')
    out=[]
    for k in range(15):
        r=run(folder,k,w);out.append(r)
        print(k,sum(r['valid_addresses_per_tag_shift']),r['example'],file=sys.stderr,flush=True)
    print(json.dumps(out,indent=2))
    if '--require-all' in sys.argv[2:] and any(sum(r['valid_addresses_per_tag_shift'])!=32*N for r in out):
        raise SystemExit('Not a universal 35-bit XOR family')
