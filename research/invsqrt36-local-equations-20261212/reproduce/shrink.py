"""Local semantics-preserving optimization for a Syed Asad Ali invsqrt derivative. See NOTICE."""
from fast import *
from inv_guard import audit
from native_kmb import NativeKMB
import kickmix,json
from expected import count
def parse(src):
    B,G,depth,dead,p=audit(NativeKMB.read(src))
    return B,G,depth,dead
def simplify(L):
    # Drop stack frames empty of operations, join repeated scopes when the guard is stable.
    S=[[]];R=[]
    for l in L:
        g,w,j,c=op(l)
        if g=='PUSH_CONDITION':
            R.append((c,len(S[-1])));S.append([])
        elif g=='POP_CONDITION':
            c,_=R.pop();u=S.pop()
            if len(u)==0:continue
            if len(u)==1 and ' if ' not in u[0]:
                S[-1].append(u[0]+f' if b{c}');continue
            S[-1].extend([f'PUSH_CONDITION if b{c}']+u+['POP_CONDITION'])
        else:S[-1].append(l)
    assert len(S)==1
    return S[0]
def merge(L):
    # Each scope is represented by a list. Concatenate adjacent scopes with equal guard.
    S=[(None,[],set())]
    for l in L:
        g,w,j,c=op(l)
        if g=='PUSH_CONDITION':S.append((c,[],set()));continue
        if g=='POP_CONDITION':
            c,A,M=S.pop();S[-1][2].update(M)
            if not A:continue
            v=(c,A,M)
        else:
            m=set() if j==None else {j}
            S[-1][2].update(m)
            v=(c,[l.split(' if ')[0]],m)
        A=S[-1][1]
        if A and v[0]!=None and A[-1][0]==v[0] and v[0] not in A[-1][2]:
            A[-1][1].extend(v[1]);A[-1][2].update(v[2])
        else:A.append(v)
    def gen(v):
        if isinstance(v,str):return [v]
        c,a,M=v
        W=[z for l in a for z in gen(l)]
        if c==None:return W
        if len(W)==1 and ' if ' not in W[0]:return [W[0]+f' if b{c}']
        if len(W)<=3 and all(' if ' not in l and not 'CONDITION' in l for l in W) and c not in M:return [l+f' if b{c}' for l in W]
        return [f'PUSH_CONDITION if b{c}']+W+['POP_CONDITION']
    assert len(S)==1
    return [l for v in S[0][1] for l in gen(v)]
def commute(L,G):
    # Involutions with equal Boolean activation. Read/write both for a measured qubit.
    out=[];prev={};seen=[[] for _ in range(36)];M=[]
    for l,guard in zip(L,G):
        g,w,j,c=op(l)
        if g.endswith('X'):r=set(w[:-1]);d={w[-1]}
        elif g.endswith('SWAP'):r=set(w);d=set(w[-2:])
        elif g=='HMR':r=d=set(w)
        else:r=set(w);d=set()
        key=(g,tuple(sorted(r)),tuple(sorted(d)),guard)
        if g in ('X','CX','CCX','Z','CZ','CCZ','NEG','SWAP','CSWAP'):
            k=prev.get(key,-1)
            if k>=0 and out[k]:
                ok=True
                for a in r|d:
                    for t in reversed(seen[a]):
                        if t<=k:break
                        if not out[t]:continue
                        u,v=M[t]
                        if r&v or d&u:ok=False;break
                    if not ok:break
                if ok:out[k]=None;prev.pop(key);continue
            prev[key]=len(out)
        for a in r|d:seen[a].append(len(out))
        out.append(l);M.append((r,d))
    return [x for x in out if x]
def write(L,path):
 kickmix.Circuit('\n'.join(raw[:23]+L)+'\n').to_file(path,format='kmb')
def compile(src,dest,mode=-1,passes=3):
 L=str(kickmix.Circuit.from_file(src)).splitlines()[23:]
 B,G,D,dead=parse(src)
 assert all(op(L[k])[0]not in ('PUSH_CONDITION','POP_CONDITION')or k in dead for k in dead)
 T=[];stack=[]
 for i,l in enumerate(L):
    if i in dead:continue
    g,w,j,c=op(l)
    if g=='PUSH_CONDITION':stack.append(G[i]==1)
    if g=='POP_CONDITION':
        if stack.pop():continue
    if g=='PUSH_CONDITION' and stack[-1]:continue
    if G[i]==1:l=l.split(' if ')[0]
    T.append(l)
 assert not stack
 L=merge(T);write(L,dest)
 for j in range(passes):
    B,G,*_=parse(dest);L=commute(L,G)
    L=merge(L);write(L,dest)

 return count(dest)
