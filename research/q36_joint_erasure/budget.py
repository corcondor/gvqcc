#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Exact correlated HMR cost budget on #488, not a new official score.
Uses the inherited exact reconstruction and classical guard BDD.
"""
import sys, importlib.util, json
from pathlib import Path
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
ROOT=Path(__file__).resolve().parent.parent
spec=importlib.util.spec_from_file_location("hmr488", ROOT/"q36_hmr_exact_guard/reproduce.py")
M=importlib.util.module_from_spec(spec);spec.loader.exec_module(M)
@lru_cache(None)
def pfix(D,a,u,x,v,y):
    if a<2:return Fraction(a)
    w,l,h=D.nodes[a]
    if w==u:return pfix(D,h if x else l,u,x,v,y)
    if w==v:return pfix(D,h if y else l,u,x,v,y)
    return (pfix(D,l,u,x,v,y)+pfix(D,h,u,x,v,y))/2
def p1(D,g,v):return 2*D.prob(g)-D.p0(g,v)
def scan(raw):
    h,_,rows=M.read(raw)
    D,gs,ids=M.guards(rows,h[3]);loc={v:i for i,v in ids.items()}
    paid=Counter(g for r,g in zip(rows,gs) if r[0]&127 in (48,49,50))
    imp=defaultdict(Fraction);joint=defaultdict(lambda:[Fraction(0)]*4)
    for g,n in paid.items():
        vs=sorted(D.support(g));p=D.prob(g)
        for v in vs:imp[v]+=n*(p-D.p0(g,v))
        for u,v in combinations(vs,2):
            for z,(x,y) in enumerate(product((0,1),repeat=2)):
                a=D.p0(g,u) if x==0 else p1(D,g,u)
                b=D.p0(g,v) if y==0 else p1(D,g,v)
                joint[u,v][z]+=n*(a+b-p-pfix(D,g,u,x,v,y))
    out=[]
    for (u,v),d in joint.items():
        i,j=loc[u],loc[v];p=D.prob(gs[i])
        for z,(x,y) in enumerate(product((0,1),repeat=2)):
            s=(1-2*x)*imp[u]+(1-2*y)*imp[v]+d[z]
            q=D.p0(gs[j],u) if x==0 else p1(D,gs[j],u)
            if p and q and s>p+q:
                out.append(dict(i=i,j=j,first_coin=x,second_coin=y,saving=str(s),
                    one_each_net=str(s-p-q),first_active=str(p),second_active=str(q)))
    out.sort(key=lambda r:Fraction(r["one_each_net"]),reverse=True)
    assert len(joint)==234
    assert [(r["i"],r["j"],r["saving"]) for r in out]==[(23852,23925,"29/8"),(23924,23925,"25/8")],out
    return dict(co_support_pairs=len(joint),conditional_budgets=out,physical_gain=False,official=False)
if __name__=="__main__":
    C=M.cross
    official=C.reconstruct(C.lzma.decompress(C.base64.b64decode(C.DONOR_B64,validate=True)))
    base=C.fuse(official);raw,_=C.merge(base,C.pr469.prune(base),"469")
    new,_=M.emit(raw)
    assert M.sha(new)=="4400707e65260205c82a7cdc66df32ce21bdbcf8e223c92d8b28c33726b3f98e"
    result=scan(new)
    Path("joint_budget_receipt.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))
