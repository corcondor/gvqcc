"""Move the q10/q33 restoration past the next adder; test the new interfaces."""
from obstruction import X, SHA, s, n, sym, insert, reduce, span, positions, combinations, json
def evaluate(q,f):
    B={}
    insert(sym.ALL,B)
    wires=[i for i,w in enumerate(q) if insert(w,B) is None]
    rank1=len(B)
    for i,j in combinations(wires,2):
        insert(q[i]&q[j],B)
    d2=len(B)
    assert reduce(f,B)[0]
    aux=B.copy()
    kernel=[]
    for j in wires+[36]:
        h=f if j==36 else f&q[j]
        rel=insert(h,aux,1<<j)
        if rel is not None:kernel.append(rel)
    viable=[]
    for m in span(kernel)[1:]:
        g=0
        for j in positions(m):g^=sym.ALL if j==36 else q[j]
        A={}
        insert(g,A)
        for w in q:insert(g&w,A)
        if not reduce(f&g,A)[0]:viable.append(m)
    for i,j,k in combinations(wires,3):
        insert(q[i]&q[j]&q[k],B)
    outside=bool(reduce(f,B)[0])
    return dict(rank1=rank1,rank2=d2,rank3=len(B),outside_D2=True,outside_D3=outside,
                affine_kernel_mod_D2=kernel,affine_on_ones=viable,
                data_product_lower_bound=3 if outside or not viable else 2)
def run():
    X.apply(s[:17091])
    assert not any(any(p) for p in X.q)
    assert not X.q[23]
    def current():return [v.get(frozenset(),0) for v in X.q]
    q=current();a=q[10];b=q[33]
    seed=sym.ALL^b^((q[2]^q[5])&(q[12]^b))
    q[33]^=a;q[10]=0
    assert s[17091:17098]==['CX q12 q33','CX q5 q2','CCX q2 q33 q23','CX q5 q2','CX q12 q33','CX q33 q23','X q23']
    X.apply(s[X.clock:17110])
    assert X.q[23]==sym.scalar(seed)
    before=evaluate(q,seed)
    assert before['outside_D3']
    post=[]
    for t in (17270,17350,17365):
        X.apply(s[X.clock:t])
        assert not any(any(p) for p in X.q)
        q=current()
        assert q[10]==a and q[33]==b
        q[33]^=a;q[10]=0
        post.append(dict(cut=t,**evaluate(q,a)))
    return dict(parent=SHA,inputs=n,seed_cut=17091,seed_q23=before,late_restore_q10=post)
if __name__=='__main__':print(json.dumps(run(),indent=2))
