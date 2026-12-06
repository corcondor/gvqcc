"""Source-integrated fixed-profile half-degree Forney transform.
Port of #326/#329/#333 and #653; no runtime profile selection.
Inputs standard monic degree35 P, degree<35 N, 60 zero work bits.
Output P and V = N/P' mod P, then inverse restores N.
All field inverse XORs use measured tower, including totalized zero.
"""
import argparse, collections, hashlib, json, struct
from pathlib import Path
import packed_return as pr
import packed_quotient as pq
from odd_return import OddTape
import forney as f

class Fusion(pq.Packed):
    couple=OddTape.couple
    def inverse_add(self,a,z):
        assert len(set(a+z))==24
        self.ops.append(('I',tuple(a),tuple(z)))
        self.reciprocals+=1

def inv_emit(c,a,z,work):
    assert len(a)==len(z)==12 and len(work)>=21 and len(set(a+z+work))==len(a+z+work)
    c.tmp=work[:3];norm64=work[3:9];norm8=work[9:12];inv8=work[12:15];inv64=work[15:21]
    D=[f.dot([1<<q for q in a],r) for r in f.rows_for([1<<i for i in range(12)],lambda a:f.C12[a],12)]
    A,B=D[:6],D[6:]
    l=f.rows_for(f.B64,lambda a:f.C64[f.mul(a,a)],6)
    r=f.rows_for(f.B64,lambda a:f.C64[f.mul(f.DEL,f.mul(a,a))],6)
    clean64=c.product(A,B,f.T64,norm64,[f.dot(A,u)^f.dot(B,v) for u,v in zip(l,r)])
    U,V=[1<<q for q in norm64[:3]],[1<<q for q in norm64[3:]]
    l=f.rows_for(f.B8,lambda a:f.C8[f.mul(a,a)],3)
    r=f.rows_for(f.B8,lambda a:f.C8[f.mul(f.EPS,f.mul(a,a))],3)
    clean8=c.product(U,V,f.T8,norm8,[f.dot(U,u)^f.dot(V,v) for u,v in zip(l,r)])
    G=[1<<q for q in norm8]
    linear=[f.dot(G,l) for l in f.rows_for(f.B8,lambda a:f.C8[f.powf(a,6)],3)]
    terms=[]
    for i in range(3):
        for j in range(i+1,3):
            u,v=f.B8[i],f.B8[j]
            terms.append((1<<i,1<<j,f.C8[f.powf(u^v,6)^f.powf(u,6)^f.powf(v,6)]))
    cleani=c.product(G,G,terms,inv8,linear)
    I=[1<<q for q in inv8]
    cleanlo=c.product([u^v for u,v in zip(U,V)],I,f.T8,inv64[:3])
    cleanhi=c.product(V,I,f.T8,inv64[3:])
    J=[1<<q for q in inv64]
    for X,k in (([u^v for u,v in zip(A,B)],0),(B,6)):
        ts=[(l,r,f.xor(f.B12[k+i] for i in f.bits(v))) for l,r,v in f.T64]
        c.product(X,J,ts,z)
    cleanhi();cleanlo();cleani();clean8();clean64()

def permutation(t,words,source):
    cur=list(range(len(words)))
    assert sorted(source)==cur
    for i,k in enumerate(source):
        j=cur.index(k)
        if i!=j:t.swapword(words[i],words[j]);cur[i],cur[j]=cur[j],cur[i]

def construct(profile):
    m=17
    A,B,C,D,c,work=pq.layout(m)
    words=A+B+C+D+[c]
    t=Fusion(work,True)
    for w in words:t.frob(w,-1)
    perm=list(range(0,35,2))+list(range(1,35,2))+list(range(35,69,2))+list(range(36,70,2))+[69]
    permutation(t,words,perm)
    # #329 packed solve followed by #333 interleaved odd Toeplitz return.
    for i in range(m):t.madd(B[i],c,C[i])
    s=len(t.ops)
    for i in range(m):t.madd(B[i],A[-1],A[i])
    e=len(t.ops)
    t.solve(B,A[:-1],[C,D],profile)
    t.ops.extend(reversed(t.ops[s:e]))
    tr=A[::-1][:m];s=len(t.ops)
    t.divide(tr,B[::-1],True);e=len(t.ops)
    t.couple(tr,C,D,c,True)
    t.ops.extend(reversed(t.ops[s:e]))
    # P in A,B; V in F=C, E1..17=D, E0=c. Restore natural coefficient order.
    out=[i//2 if i%2==0 else 18+i//2 for i in range(35)]
    out += [69 if i==0 else 52+i//2-1 if i%2==0 else 35+i//2 for i in range(35)]
    permutation(t,words,out)
    for w in words:t.frob(w,1)
    return t,work

def reverse_ops(ops):
    for g in reversed(ops):
        if g[0]=='S':yield ('S',g[1],g[3],g[2])
        else:yield g

def serialize(c,path):
    sections={i:bytearray() for i in range(1,10)};p=lambda v:struct.pack('<I',v)
    cnt=collections.Counter()
    for t,a,b,d,m,k in c.g:
        sections[1].append(t);cnt[t]+=1;ar=(t>>4)&3
        if ar==1:sections[7]+=p(a)
        elif ar==2:sections[5]+=p(a);sections[6]+=p(b)
        elif ar==3:sections[2]+=p(a);sections[3]+=p(b);sections[4]+=p(d)
        if t&64:sections[8]+=p(m)
        if t&128:sections[9]+=p(k)
    paid=cnt[48]+cnt[49]
    with Path(path).open('wb') as out:
        out.write(bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf')+struct.pack('<IIII',2,c.q,c.c,1))
        out.write(struct.pack('<9Q',len(c.g),paid,len(sections[5])//4,len(sections[7])//4,len(sections[8])//4,len(sections[9])//4,0,0,0))
        reg=struct.pack('<II',1,c.q)+b'W'+b''.join(p(i|0x80000000) for i in range(c.q))
        out.write(struct.pack('<QQ',0,len(reg)));out.write(reg)
        for k,v in sections.items():out.write(struct.pack('<QQ',k,len(v)));out.write(v)
        # KMB v2 requires angle and info-tag packets even when both counts are zero.
        out.write(struct.pack('<QQ',10,0))
        out.write(struct.pack('<QQQ',11,8,0))
    with Path(path).open('rb') as x:sha=hashlib.file_digest(x,'sha256').hexdigest()
    return dict(Q=c.q,paid=paid,CCX=cnt[49],CCZ=cnt[48],HMR=cnt[80],ops=len(c.g),bits=c.c,sha256=sha)

def emit(ops,work):
    c=f.Circuit();c.q=900;c.c=0
    invwork=[i for w in work[1:] for i in w][:21]
    # Amortize the exact 66-CCX measured tower; emit actual gates for every invocation.
    cache={}
    def inverse(a,z):
        key=tuple(a)+tuple(z)
        # Store templates in local wire coordinates, then relocate coins.
        if not cache:
            x=f.Circuit();x.c=0;x.q=45;inv_emit(x,list(range(12)),list(range(12,24)),list(range(24,45)))
            assert sum(g[0]==49 for g in x.g)==66
            cache['template']=x.g;cache['bits']=x.c
        mp=list(a)+list(z)+invwork;off=c.c
        for t,u,v,w,m,k in cache['template']:
            c.emit(t,mp[u],mp[v] if v>=0 else -1,mp[w] if w>=0 else -1,m+off if t&64 else 0,k+off if t&128 else 0)
        c.c+=cache['bits']
    def plain(g):
        if g[0]==0:c.cx(g[1],g[2])
        elif g[0]==1:c.ccx(g[1],g[2],g[3])
        else:raise ValueError(g)
    def madd(a,b,t):
        buf=pr.Tape();buf.madd(a,b,t)
        for g in buf.ops:plain(g)
    # Dirty scaling, old word cleared by measurement; all 144 product phase terms
    # repaid using only classically conditioned CZ. No extra paid gate.
    phase_terms=[(i,j,k) for i in range(12) for j in range(12) for k in f.bits(f.mul(1<<i,1<<j))]
    temp=work[4]
    for g in ops:
        if g[0]=='I':inverse(g[1],g[2])
        elif g[0]=='S':
            _,a,d,di=g
            madd(a,d,temp)
            for u,v in zip(a,temp):c.emit(34,u,v)
            coins=[c.hmr(v) for v in temp]
            for i,j,k in phase_terms:c.cz(a[i],di[j],coins[k])
        else:plain(g)
    return c

def main():
    a=argparse.ArgumentParser();a.add_argument('--profile',default=','.join(map(str,range(16,-1,-1))));a.add_argument('--prefix',default='half');args=a.parse_args()
    profile=list(map(int,args.profile.split(',')))
    pr.check_rank42()
    t,work=construct(profile)
    for name,ops in [('forward',iter(t.ops)),('reverse',reverse_ops(t.ops))]:
        c=emit(ops,work);rec=serialize(c,args.prefix+'_'+name+'.kmb')
        rec.update(profile=profile,direction=name,scales=t.scales,reciprocals=t.reciprocals)
        print(json.dumps(rec),flush=True)
        Path(args.prefix+'_'+name+'.json').write_text(json.dumps(rec,indent=2)+'\n')
        del c
if __name__=='__main__':main()
