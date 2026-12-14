"""e7a5: physically scheduled 14 pulse even restoration plus W=P1*x16."""
import kickmix as km
import hashlib,sys,tempfile
from pathlib import Path
from functools import reduce
from operator import xor
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def read(file):
    with tempfile.TemporaryDirectory()as tmp:
        p=Path(tmp)/'raw.kmx';km.Circuit.from_file(str(file)).to_file(str(p),format='kmx')
        return p.read_text().splitlines()
PARENT='e7a5321047da7dfc655d6cd6c81c8376dfd01146e95a9d185191ee6a34c96edb'
steps=[[682,409],[682,614],[1228,3752],[1638,3413],[2046,256],[1332,729],[1170,33206],[422,99181],[1436,232156],[602,372329],[1686,927222],[1362,2078603],[6,2655960],[1020,7546624]]
target=[7209985,14972930,5522436,13339656,3039248,1508384,5532736,13342848,4210944,15951360,4194304]
P=[22,0,4,2,6,10,12,26,16,21]
U=[22,0,4,6,2,10,12,26,16,21]
SC={13:0x2aa,17:0x4cc,28:0xf0,29:0x700,9:0xa0,25:0xc0,30:0x8,31:0x600}
pool=P+[15,7,8,14,23,24]
def bits(v):
    while v:
        b=v&-v;yield b.bit_length()-1;v^=b
def dot(v,m):return reduce(xor,(v[i]for i in bits(m)),0)
def reduce0(v,r):
    m=0
    while v:
        k=v.bit_length()-1
        if k not in r:break
        y,q=r[k];v^=y;m^=q
    return v,m
def basis(L):
    r={};vec=[]
    for i,v in enumerate(L):
        w,m=reduce0(v,r)
        if w:r[w.bit_length()-1]=(w,m^(1<<i));vec.append(v)
    return vec,r
def coordinates(v,r):
    w,m=reduce0(v,r);assert not w,(v,w);return m
def transform(before,after):
    # CX and SWAP on an independent basis of the same linear frame.
    assert len(before)==len(after)
    G,r=basis(before)
    assert len(G)==len(before)
    a=[coordinates(w,r)for w in after]
    ops=[]
    for i in range(len(a)):
        if not a[i]>>i&1:
            j=next(j for j in range(i+1,len(a))if a[j]>>i&1)
            a[i],a[j]=a[j],a[i]
            ops.append(f'SWAP q{pool[i]} q{pool[j]}')
        for j in range(len(a)):
            if j!=i and a[j]>>i&1:
                a[j]^=a[i];ops.append(f'CX q{pool[i]} q{pool[j]}')
    assert a==[1<<i for i in range(len(a))]
    return ops[::-1]
def pulse(src,dst,sbits):
    assert src and dst not in src and sbits
    work=[f'CX q{i} q{src[0]}'for i in src[1:]]+[f'CX q{i} q{sbits[0]}'for i in sbits[1:]]
    return work+[f'CCX q{sbits[0]} q{src[0]} q{dst}']+work[::-1]
def pack(f):return sum(f(s)<<((10-s)*(11-s)//2)for s in range(11))
def active(g):return pack(lambda s:((1<<min(10,11-s))-1)if g>>s&1 else 0)
def synth():
    # formal symbols Y_0..Y_9, Z_0..Z_13; at each cut retain only projections needed later
    # extra outputs G=10757 and H=5 are linear combinations of Z, not extra paid gates.
    Y=[pack(lambda s:(1<<(j-s)if j>=s else 0)^((397>>j&1)<<(10-s)if s else 0))for j in range(10)]
    X=[pack(lambda s:1<<j if j<11-s else 0)for j in range(10)]
    vec=Y[:];F=list(SC.values());_,sf=basis(F);assert len(sf)==8
    for f,u in steps:vec.append(active(f)&dot(vec,u))
    assert [dot(vec,t)for t in target]==X+[X[8]&active(2046)]
    allout=target+[10757<<10,5<<10]
    V=[basis([w&((1<<(j+10))-1)for w in allout+[u for f,u in steps[j:]]])[0]for j in range(15)]
    assert V[0]==[1<<i for i in range(10)] and V[-1]==allout
    print('ranks',list(map(len,V)))
    # old CZ q4(q28^q9) and CZ q2(q17^q25) on the two intervening states
    # references original transformed even lane on rows 20445..20551
    a=dict(zip(P,Y));sc={13:0x2aa,17:0x4cc,28:0xf0,29:0x700,9:0xa0,25:0x462,23:0x4cc};obs=0
    for i in [*range(20445,20488),20531,20532,20533,20535,20538,20543,20545,20546,20547,20548,20550]:
        v=K[i].split();g=v[0];h=[int(x[1:])for x in v[1:]if x[0]=='q']
        if g=='CX':
            b=sc if 23 in h else a
            b[h[1]]^=b[h[0]]
        elif g=='CSWAP':
            u,l,r=h;m=active(sc[u])&(a[l]^a[r]);a[l]^=m;a[r]^=m
        elif g=='CZ':
            assert v[-1]=='b520';obs^=a[h[0]]&active(sc[h[1]])
        else:raise ValueError(v)
    # HMR term ledger and eligible products: after each erasure only live columns can pay for it.
    plan=[];demands=[(0,520,obs),(0,528,obs)]
    b=6053
    def drop(src,post):
        nonlocal b
        assert src[:len(post)]==post
        gates=[]
        for j in range(len(src)-1,len(post)-1,-1):
            charge=dot(vec,src[j]);demands.append((len(plan)+1,b,charge))
            gates.append(f'HMR q{pool[j]} b{b}');b+=1
        return gates
    for j,(f,u)in enumerate(steps):
        before=V[j];after=V[j+1];n=len(before);p=1<<(10+j)
        fg=[list(SC)[i]for i in bits(coordinates(f,sf))]
        ops=[]
        if n<16:
            src=before+[p];addr=n
        else:
            g=next(w for w in after if w&p);y=g^p;rest=[w^(g if w&p else 0)for w in after if w!=g]
            s=basis(rest+[u])[0]
            assert len(basis(s+[y])[0])==len(s)+1
            for v in before:
                if len(basis(s+[v,y])[0])==len(s)+2:s.append(v)
            assert len(s)==n-1
            ops+=transform(before,s+[y])
            src=s+[g];addr=n-1
        w=coordinates(u,basis(src[:addr])[1])
        ops+=pulse([pool[i]for i in bits(w)],pool[addr],fg)
        ext=basis(after+src)[0];assert len(ext)==len(src)
        ops+=transform(src,ext)
        ops+=drop(ext,after);plan.append(ops)
    cur=allout[:]
    while len(cur)>11:plan.append(drop(cur,cur[:-1]));cur.pop();V.append(cur[:])
    assert len(V)==len(plan)+1
    table=[[]for _ in V]
    for born,m,charge in demands:
        B=[];ops=[]
        for k in range(born,len(V)):
            for i,v in enumerate(V[k]):
                x=dot(vec,v)
                B.append(x);ops.append((k,f'Z q{pool[i]} if b{m}'))
                for iq,f in SC.items():
                    B.append(x&active(f));ops.append((k,f'CZ q{pool[i]} q{iq} if b{m}'))
            _,r=basis(B)
            if not reduce0(charge,r)[0]:break
        w=coordinates(charge,r)
        print('correction',m,'born',born,'last',k,'terms',w.bit_count())
        for i in bits(w):j,u=ops[i];table[j].append(u)
    out=table[0][:]
    for j,v in enumerate(plan):out+=v+table[j+1]
    assert pool[10]==15
    return out+['SWAP q2 q6']
def build(src,dst):
    global K
    assert sha(src)==PARENT
    K=['']+read(src)
    assert K[20933]=='HMR q17 b2410' and K[21028]=='HMR q28 b2417' and K[21041]=='CCZ q8 q9 q13'
    assert not set(f'b{i}'for i in range(6053,6070))&set(' '.join(K).split())
    seq=synth()
    skip={*range(20445,20488),*range(20532,20537),20543,*range(20547,20552),20557,*range(20559,20563),20567,20573,20579,*range(20581,20585),*range(20609,20617),20617,20619,20623,20625,20630,20632,*range(20636,20645),*range(20646,20654),20704,*range(20740,20797)}
    ops=K[1:20445]+[K[i]for i in range(20445,20740) if i not in skip and not K[i].endswith('if b2701')]
    ops+=seq+K[20797:21030]
    ops+=K[21035:21040]+['X q34','CX q15 q13','CCZ q34 q9 q13','CX q15 q13','X q34','CZ q9 q13 if b2410']
    ops+=K[21051:21069]+['HMR q15 b2437','CZ q13 q16 if b2437']+K[21069:]
    out=km.Circuit('\n'.join(ops)+'\n')
    out.to_file(str(dst),format='kmb')
    assert read(dst)==ops
    print('parent',sha(src),'target',sha(dst),'ops',len(out),'maxpaid',out.operation_statistics().num_toffoli_like,'depth',out.reaction_depth(),'Q',out.num_qubits,'bits',out.num_bits)
if __name__=='__main__':build(*sys.argv[1:])

