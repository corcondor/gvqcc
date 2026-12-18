"""Enriched-algebra 2-AND search.  Generators: the 5 entry values plus extra wire-affine forms.
Everything is exact over the measured care table (which is itself exact over all 3,133,452 inputs)."""
import numpy as np, itertools

class Alg:
    def __init__(self, planes, fbits, names):
        """planes: list of uint8 arrays (len NX) - the generators.  fbits: uint8 array - the target."""
        self.n=len(planes); self.names=names
        idx=np.zeros(len(fbits),dtype=np.int64)
        for k,p in enumerate(planes): idx |= (p.astype(np.int64)<<k)
        N=1<<self.n
        cnt=np.bincount(idx,minlength=N)
        s1=np.bincount(idx,weights=fbits.astype(np.float64),minlength=N)
        self.care=[i for i in range(N) if cnt[i]>0]
        self.determined=all((s1[i]==0 or s1[i]==cnt[i]) for i in self.care)
        self.tt=np.zeros(N,dtype=np.uint8)
        for i in self.care: self.tt[i]= 1 if s1[i]>0 else 0
        self.N=N; self.cnt=cnt
        self.caremask=0
        for i in self.care: self.caremask|=(1<<i)
        pts=np.arange(N)
        self.varv=[((pts>>k)&1).astype(np.uint8) for k in range(self.n)]
        AFF=[]
        for l0 in range(2):
            for bs in range(N):
                v=np.full(N,l0,dtype=np.uint8)
                for k in range(self.n):
                    if (bs>>k)&1: v^=self.varv[k]
                AFF.append(self.m(v))
        self.AFF=sorted(set(AFF))
        self.basis=[]; self.piv=[]
        for A in self.AFF: self._add(A)
        self.F=self.m(self.tt); self.RF=self.red(self.F)
    def m(self,v):
        r=0
        for i in range(self.N):
            if v[i]: r|=(1<<i)
        return r
    def _add(self,A):
        r=A&self.caremask
        for p,bv in zip(self.piv,self.basis):
            if (r>>p)&1: r^=bv
        if r:
            self.piv.append(r.bit_length()-1); self.basis.append(r); return True
        return False
    def red(self,v):
        r=v&self.caremask
        for p,bv in zip(self.piv,self.basis):
            if (r>>p)&1: r^=bv
        return r
    def mindeg(self):
        """exact minimum degree of f over the care set"""
        for d in range(0,self.n+1):
            piv={}
            for mk in range(self.N):
                if bin(mk).count('1')>d: continue
                v=np.ones(self.N,dtype=np.uint8)
                for k in range(self.n):
                    if (mk>>k)&1: v&=self.varv[k]
                x=self.m(v)&self.caremask
                while x:
                    h=x.bit_length()-1
                    if h in piv: x^=piv[h]
                    else: piv[h]=x; break
            y=self.F&self.caremask
            while y:
                h=y.bit_length()-1
                if h in piv: y^=piv[h]
                else: break
            if y==0: return d
        return None
    def search2(self, first_only=True, verbose=False):
        """complete enumeration of every 2-AND straight-line program over affine forms in these generators.
        P1=A*B ; C'=L1^g*P1 ; D'=L2^d*P1 ; P2=C'*D' ; out = affine ^ al*P1 ^ be*P2"""
        AFF=self.AFF; nA=len(AFF)
        P1set={}
        for i in range(nA):
            for j in range(i,nA): P1set.setdefault(AFF[i]&AFF[j],(i,j))
        sols=[]; nprog=0
        for p1,(ia,ib) in P1set.items():
            r1=self.red(p1)
            for al in (0,1):
                nprog+=1
                if self.RF ^ (r1 if al else 0)==0: sols.append(dict(kind='1AND',A=ia,B=ib,al=al))
            cand=[(AFF[li]^(p1 if g else 0),li,g) for g in (0,1) for li in range(nA)]
            rc=[(self.red(cv),cv,li,g) for cv,li,g in cand]
            for r_c,cv,li,g in rc:
                for r_d,dv,lj,d in rc:
                    r2=self.red(cv&dv); nprog+=1
                    for al in (0,1):
                        if self.RF ^ (r1 if al else 0) ^ r2==0:
                            sols.append(dict(kind='2AND',A=ia,B=ib,L1=li,g=g,L2=lj,d=d,al=al))
                            if first_only: return sols,nprog,len(P1set)
        return sols,nprog,len(P1set)
    def aff_str(self,i):
        A=self.AFF[i]
        # recover coefficients
        out=[]
        const = (A>>0)&1
        for k in range(self.n):
            if ((A>>(1<<k))&1) ^ const: out.append(self.names[k])
        s='^'.join(out) if out else '0'
        return ('1^'+s) if const else s
