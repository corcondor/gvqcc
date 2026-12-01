# SPDX-License-Identifier: Apache-2.0
# Native API contract stub; not KickMix. Exact source adapter tested coefficientwise.
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'qv2_889_restricted19'))
from retained_core import *
F=(1<<64)-1
class KM:
    array=staticmethod(list)
    class GF2Field:
        def __init__(self,n):assert n==6
        @staticmethod
        def mul(a,b):return mul(a,b)
class Builder:
    def __init__(self,h):
        self.q={i:sum(1<<x for x in range(64) if x>>i&1) for i in range(6)};self.b={};self.nq=6;self.nb=100;self.n=0;self.stack=[F];self.p=0;self.paid=0;self.peak=6;self.h=h
    def alloc_qubits(self,n):
        r=list(range(self.nq,self.nq+n));self.nq+=n;self.q.update({i:0 for i in r});self.peak=max(self.peak,len(self.q));return r
    def alloc_bits(self,n):
        r=list(range(self.nb,self.nb+n));self.nb+=n;self.b.update({i:0 for i in r});return r
    def free(self,ws):
        for i in ws:
            if i in self.q:assert not self.q[i];del self.q[i]
            else:del self.b[i]
    def push_condition(self,m):self.stack.append(self.stack[-1]&self.b[m])
    def pop_condition(self):self.stack.pop()
    def x(self,a):self.q[a]^=self.stack[-1]
    def cx(self,a,b):self.q[b]^=self.q[a]&self.stack[-1]
    def ccx(self,a,b,c):self.paid+=1;self.q[c]^=self.q[a]&self.q[b]&self.stack[-1]
    def swap(self,a,b):self.q[a],self.q[b]=self.q[b],self.q[a]
    def hmr(self,qs,bs):
        for i,j in zip(qs,bs):
            v=F if self.h>>self.n&1 else 0;self.n+=1;self.b[j]=v;self.p^=v&self.q[i];self.q[i]=0
    def z(self,a):self.p^=self.q[a]&self.stack[-1]
    def cz(self,a,b):self.p^=self.q[a]&self.q[b]&self.stack[-1]
    def neg(self):self.p^=self.stack[-1]
if __name__=='__main__':
    inv=[0]+[next(b for b in range(1,64) if mul(a,b)==1) for a in range(1,64)]
    want=[sum(1<<x for x in range(64) if inv[x]>>i&1) for i in range(6)];res={}
    for mode in ('partial','hybrid','full'):
        for h in [0]+[1<<i for i in range(18)]:
            b=Builder(h);old=b.q.copy();iv,ticket=open_cache(b,KM,list(range(6)),mode);assert [b.q[i] for i in iv]==want
            live=len(b.q);close_cache(b,KM,list(range(6)),iv,ticket);assert b.q==old and b.p==0 and not b.b and b.stack==[F]
        res[mode]=dict(paid=b.paid,live=live,peak=b.peak,hmr=b.n,checks=64*19,errors=0)
    assert [r['paid'] for r in res.values()]==[28,22,19]
    print(json.dumps(res,indent=2))
