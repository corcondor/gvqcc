# exhaustive minimal multiplicative complexity search for multi-output functions
# each AND = product of two linear forms from span(1, inputs, previous ANDs)
import sys, itertools
def make_vars(n):
    N=1<<n; full=(1<<N)-1
    vs=[]
    for i in range(n):
        m=0
        for k in range(N):
            if (k>>i)&1: m|=1<<k
        vs.append(m)
    return N,full,vs
def reduce(v,basis):  # basis: dict pivot->vec, pivot=highest bit
    while v:
        p=v.bit_length()-1
        if p in basis: v^=basis[p]
        else: return v
    return 0
def add(basis,v):
    v=reduce(v,basis)
    if v:
        b=dict(basis); b[v.bit_length()-1]=v; return b
    return None
def span_forms(gens):
    out=[0]
    for g in gens: out=out+[x^g for x in out]
    return out
def residual_dim(targets,basis):
    rb={}
    d=0
    for t in targets:
        r=reduce(t,basis)
        r=reduce(r,rb)
        if r: rb[r.bit_length()-1]=r; d+=1
    return d
def search(targets,n,maxand,extra_gen_full=True):
    N,full,vs=make_vars(n)
    basis={}
    for v in [full]+vs: basis=add(basis,v) or basis
    gens=list(vs)   # linear generators (excluding const)
    sols=[]
    d0=residual_dim(targets,basis)
    print('initial nonlinear dim',d0, flush=True)
    if d0>maxand: return []
    def subspaces(gs):
        forms=span_forms(gs)[1:]
        seen=set()
        for i in range(len(forms)):
            for j in range(i+1,len(forms)):
                u,v=forms[i],forms[j]
                key=frozenset((u,v,u^v))
                if key in seen: continue
                seen.add(key); yield u,v
    def rec(basis,gens,k,chain):
        d=residual_dim(targets,basis)
        if d==0:
            sols.append(list(chain)); return True
        if d>maxand-k: return False
        found=False
        for u,v in subspaces(gens):
            p=u&v
            nb=add(basis,p)
            if nb is None: continue
            if residual_dim(targets,nb)!=d-1: continue
            chain.append((u,v))
            if rec(nb,gens+[p],k+1,chain): found=True
            chain.pop()
            if found and len(sols)>=3: return True
        return found
    rec(basis,gens,0,[])
    return sols
if __name__=='__main__':
    pass
