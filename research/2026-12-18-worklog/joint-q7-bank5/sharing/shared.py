"""All-input analysis of reusable CCX products around the last division round."""
import hashlib
from itertools import combinations
from pathlib import Path
import subprocess
import sys
import numpy as np
import kickmix

N=3133452
D=[35,16,34,21,18,1,27]
Y=[23,26,8,20,12,33,10]
PRE=[17857,17877,17898,17928,17962,17991,18034,18079,18120,18183]
LAST=[21010,21016,21029,21035,21050,21056,21070,21090]
POST=[21346,21381,21421,21454,21490,21531,21579,21617,21647]
ONE=(1<<N)-1
PARENT='d174b5ad0d2fbfd60f4af03559b5472be634095168368596e285b7f5d21b6e4b'

def column(x):
    return int.from_bytes(np.packbits(x,bitorder='little'),'little')

def unpack(x):
    data=x.to_bytes((N+7)//8,'little')
    return np.unpackbits(np.frombuffer(data,dtype=np.uint8),bitorder='little')[:N].astype(np.uint32)

def evaluate(path,physical=None):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==PARENT
    x=np.arange(1,N+1,dtype=np.uint32)
    q=[column((x>>i)&1)for i in range(22)]+[0]*14
    b=[False]*65536
    enabled=[True]
    P={}
    # One fixed (all-zero raw) measurement history, required for any exact
    # formula on all histories. Phase-only operations do not affect these bits.
    for i,line in enumerate(str(kickmix.Circuit.from_file(str(path))).splitlines(),1):
        if i==21090 and physical is not None:
            assert line=='CCX q14 q8 q26'
            physical.extend(q[j]for j in (9,30,15,14))
        if i==21166:
            assert line=='CX q7 q26'
            saved=q.copy()
        if i>21647:break
        op,*v=line.split()
        active=enabled[-1]
        if 'if' in v:
            active=active and b[int(v[-1][1:])]
            v=v[:-2]
        if op=='PUSH_CONDITION':enabled.append(active);continue
        if op=='POP_CONDITION':enabled.pop();continue
        if not active or op not in {'X','CX','CCX','SWAP','CSWAP','HMR','BIT_INVERT'}:continue
        a=[int(k[1:])for k in v]
        if op=='BIT_INVERT':b[a[0]]=not b[a[0]]
        if op=='X':q[a[0]]^=ONE
        if op=='CX':q[a[1]]^=q[a[0]]
        if op=='HMR':q[a[0]]=0;b[a[1]]=False
        if op in ('SWAP','CSWAP'):
            r,s=a[-2:]
            u=q[r]^q[s]
            if op=='CSWAP':u&=q[a[0]]
            q[r]^=u;q[s]^=u
        if op=='CCX':
            t=q[a[0]]&q[a[1]]
            if i in PRE+LAST+POST:P[i]=t
            q[a[2]]^=t
    assert set(P)==set(PRE+LAST+POST)
    a,b,c,d,e,f,g=[saved[j]for j in D]
    assert P[21346]==((b^e)&(b^d^g))
    assert P[21381]==((d^e^f^g)&(d^P[21346]))
    return saved,P

def rank(V):
    B={}
    for v in V:
        while v:
            j=v.bit_length()
            if j in B:v^=B[j]
            else:B[j]=v;break
    return len(B)

def denominator(tag,P):
    U,idx,t=np.unique(tag,return_index=True,return_inverse=True)
    t=t.ravel()
    assert len(U)==191
    twins=[(i,np.searchsorted(U,u+128)) for i,u in enumerate(U)
           if u<128 and u+128 in U]
    assert len(twins)==63
    masks={};diff={}
    for k in PRE+POST:
        v=unpack(P[k]);z=v[idx]
        assert np.array_equal(z[t],v)
        masks[k]=column(z)
        diff[k]=sum(int(z[i]^z[j])<<p for p,(i,j)in enumerate(twins))
    print('S,h patterns',len(U),'S with both h',len(twins))
    print('differing S counts',[(k,diff[k].bit_count()) for k in PRE+POST])
    assert rank(list(diff.values()))==17
    W=[(1<<191)-1]+[column((U>>j)&1)for j in range(7)]
    h=column(U>>7)
    assert rank(W+[masks[k]for k in POST[:2]])==10
    T=W+list(masks.values())
    T2=T+[a&b for a,b in combinations(T,2)]
    print('rank difference map',rank(list(diff.values())),'S-only directions',19-rank(list(diff.values())))
    print('full linear',rank(T),'quadratic',rank(T2),'quadratic plus h',rank(T2+[h]))
    assert (rank(T),rank(T2),rank(T2+[h]))==(27,181,182)

def main():
    saved,P=evaluate(Path(sys.argv[1]))
    x=sum(unpack(saved[j])<<i for i,j in enumerate(D+Y))
    y=unpack(saved[7])
    denominator((x%128)+(y<<7),P)
    labels=(x<<1)+y
    assert len(np.unique(labels))==len(np.unique(x))==5867
    k=LAST+POST[:2]
    master=np.unique(labels+sum(unpack(P[p])<<(15+j)for j,p in enumerate(k)))
    print('extended states',len(master))
    assert len(master)==38679
    def analyze(names,values,full=False):
        s=np.unique(master%32768+sum((v&1)<<(15+i)for i,v in enumerate(values)))
        n=14+len(values)
        data=''.join(f'{z>>1} {z&1}\n' for z in s.tolist()).encode()
        p=subprocess.run(['./span',str(n),'7'],input=data,capture_output=True,check=True)
        lines=p.stdout.decode().splitlines()
        rank7=int(lines[-1].split()[6]);outside=int(lines[-1].split()[8])
        print('features',names,'states',len(s),'rank7',rank7,'in degree <=7',1-outside,flush=True)
        if full:print('\n'.join(lines),flush=True)
        if names==[21035,21056]:
            assert len(s)==9407 and rank7==9403 and not outside
            Path('winning.txt').write_bytes(data)
        return not outside
    viable=[]
    for i,j in combinations(range(10),2):
        names=[k[i],k[j]]
        if analyze(names,[master>>(15+i),master>>(15+j)]):viable.append(names)
    print('degree 7 survivors',viable)
    assert viable==[[21035,21056]]
    for m in [2,4,6]:
        # XOR of all raw products through the selected carry.
        z=np.zeros_like(master)
        for j in range(m):z^=master>>(15+j)
        if m==2:cs=[z]
        else:cs.append(z)
    assert not analyze(['C2','C4','C6',21346,21381],cs+[master>>23,master>>24])
    if '--full' in sys.argv:
        for count in (8,10):
            assert analyze(k[:count],[master>>(15+j)for j in range(count)],True)

if __name__=='__main__':main()
