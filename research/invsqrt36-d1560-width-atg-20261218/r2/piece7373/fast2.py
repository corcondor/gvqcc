"""Complete 2-AND search, collapsed.  P1=A*B ; C'=L1^g*P1 ; D'=L2^d*P1 ; P2=C'*D' ; out=L^al*P1^be*P2.
The four (g,d) cases reduce to: multiplier H in {L1, L1^P1}, target in {f^al*P1, f^al*P1^H*P1},
condition  target in Aff + H*Aff.  Exhaustive over A,B,L1,L2,L,al,be,g,d."""
import numpy as np
class Fast:
    def __init__(self, planes, fbits, names):
        self.n=n=len(planes); self.names=names
        idx=np.zeros(len(fbits),dtype=np.int64)
        for k,p in enumerate(planes): idx |= (p.astype(np.int64)<<k)
        N=1<<n; self.N=N
        cnt=np.bincount(idx,minlength=N); s1=np.bincount(idx,weights=fbits.astype(np.float64),minlength=N)
        self.care=[i for i in range(N) if cnt[i]>0]
        self.determined=all((s1[i]==0 or s1[i]==cnt[i]) for i in self.care)
        self.caremask=0
        for i in self.care: self.caremask|=(1<<i)
        tt=np.zeros(N,dtype=np.uint8)
        for i in self.care: tt[i]=1 if s1[i]>0 else 0
        pts=np.arange(N); self.varv=[((pts>>k)&1).astype(np.uint8) for k in range(n)]
        def M(v):
            r=0
            for i in range(N):
                if v[i]: r|=(1<<i)
            return r
        self.M=M
        AFF=set()
        for l0 in range(2):
            for bs in range(N):
                v=np.full(N,l0,dtype=np.uint8)
                for k in range(n):
                    if (bs>>k)&1: v^=self.varv[k]
                AFF.add(M(v))
        self.AFF=sorted(AFF)
        self.GEN=[M(np.ones(N,dtype=np.uint8))]+[M(v) for v in self.varv]   # 1, x_1..x_n
        self.apiv=[]; self.abas=[]
        for A in self.AFF: self._ins(self.apiv,self.abas,A&self.caremask)
        self.F=M(tt); self.RF=self.red(self.F)
    @staticmethod
    def _ins(piv,bas,r):
        for p,bv in zip(piv,bas):
            if (r>>p)&1: r^=bv
        if r: piv.append(r.bit_length()-1); bas.append(r); return True
        return False
    def red(self,v):
        r=v&self.caremask
        for p,bv in zip(self.apiv,self.abas):
            if (r>>p)&1: r^=bv
        return r
    def ech(self,H):
        piv=[]; bas=[]
        for g in self.GEN:
            self._ins(piv,bas,self.red(H&g))
        return piv,bas
    def inspan(self,eb,v):
        piv,bas=eb
        for p,bv in zip(piv,bas):
            if (v>>p)&1: v^=bv
        return v==0
    def search(self, first_only=False, report=None):
        AFF=self.AFF; red=self.red; RF=self.RF
        P1={}
        for i,Ai in enumerate(AFF):
            for j in range(i,len(AFF)): P1.setdefault(Ai&AFF[j],(i,j))
        self.nP1=len(P1)
        EH={H:self.ech(H) for H in AFF}
        sols=[]; ntests=0
        for p1,(ia,ib) in P1.items():
            r1=red(p1)
            for al in (0,1):
                ntests+=1
                if RF ^ (r1 if al else 0)==0: sols.append(('1AND',ia,ib,al))
            for li,L1 in enumerate(AFF):
                for Hname,H,eb in (('L1',L1,EH[L1]),('L1^P1',L1^p1,None)):
                    if eb is None: eb=self.ech(H)
                    rHP=red(H&p1)
                    for al in (0,1):
                        t0=RF ^ (r1 if al else 0)
                        ntests+=2
                        if self.inspan(eb,t0):
                            sols.append(('2AND',ia,ib,li,Hname,'t0',al))
                            if first_only: self.ntests=ntests; return sols
                        if self.inspan(eb,t0^rHP):
                            sols.append(('2AND',ia,ib,li,Hname,'t1',al))
                            if first_only: self.ntests=ntests; return sols
        self.ntests=ntests
        return sols
