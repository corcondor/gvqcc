"""Full-domain classical mode selector. No new quantum lines or paid gates.
Source adaptation: QV2 adaptive_gauge64.py, Syed Asad Ali et al., Apache-2.0.
"""
import kickmix as km

def emit_mode(b, words, *, stage=lambda _:None):
    n=len(words)+1
    size=1<<(n-1).bit_length()
    assert all(len(w)==12 for w in words)
    a=b.alloc_bits(13*size); w=[a[13*i:13*i+13] for i in range(size)]
    b.bit_store(a,False)
    for src,dst in zip(words,w):
        b.cx(src,dst[:12])
    for j in range(n,size): b.bit_store(w[j][12],True)
    scratch=b.alloc_bits(4); gt,diff,carry0,carry1=scratch
    def greater(x,y):
        b.bit_store(gt,False)
        for u,v in zip(x,y):
            b.bit_store(diff,False); b.cx(u,diff); b.cx(v,diff)
            b.push_condition(diff); b.bit_store(gt,False); b.bit_store(gt,True,control=u); b.pop_condition()
    comps=0
    for depth in range(1,size.bit_length()):
        k=1<<depth; j=k>>1
        while j:
            for i in range(size):
                l=i^j
                if l<=i: continue
                x,y=w[i],w[l]
                greater(x,y) if (i&k)==0 else greater(y,x)
                b.push_condition(gt)
                b.cx(x,y); b.cx(y,x); b.cx(x,y)
                b.pop_condition(); comps+=1
            j>>=1
        stage(dict(stage='mode_sort',depth=depth,comparators=comps))
    run=b.alloc_bits(13); best=b.alloc_bits(13); label=b.alloc_bits(12)
    b.bit_store(run,False); b.bit_store(best,False); b.bit_store(label,False)
    for i in range(n):
        if i:
            b.bit_store(diff,False)
            for u,v in zip(w[i-1][:12],w[i][:12]):
                b.bit_store(carry0,False); b.cx(u,carry0); b.cx(v,carry0)
                b.bit_store(diff,True,control=carry0)
            b.push_condition(diff); b.bit_store(run,False); b.pop_condition()
        c,d=carry0,carry1; b.bit_store(c,True)
        for bit in run:
            b.bit_store(d,False); b.push_condition(c); b.bit_store(d,True,control=bit); b.pop_condition(); b.cx(c,bit); c,d=d,c
        greater(run,best)
        b.push_condition(gt); b.bit_store(best,False); b.cx(run,best); b.bit_store(label,False); b.cx(w[i][:12],label); b.pop_condition()
    for bits in (a,scratch,run,best): b.bit_store(bits,False); b.free(bits)
    return label,dict(candidate_count=4096,comparators=comps,virtual_zero=True,static_T=0,additional_qubits=0,full_mode=True)

def patch(A):
    A.LABEL_BITS=12
    A.select_capped64=emit_mode
