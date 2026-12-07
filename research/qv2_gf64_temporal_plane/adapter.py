# SPDX-License-Identifier: Apache-2.0
# Original QV2 m4 Matt Liston; Syed Asad Ali and contributors; see NOTICE.
from candidate_blob import raw
def mul(a,b):
    z=0
    while b:
        if b&1:z^=a
        a<<=1;b>>=1
        if a&64:a^=0x43
    return z
def inverse_xor(builder,source,target,km):
    assert len(source)==len(target)==6
    f=km.GF2Field(6)
    assert all(f.mul(1<<i,1<<j)==mul(1<<i,1<<j) for i in range(6) for j in range(6)), 'GF64 representation mismatch'
    work=builder.alloc_qubits(5)
    q=list(source)+list(target)+list(work);masks={}
    for ln in raw().decode().splitlines()[14:]:
        t=ln.split();op=t[0];ws=[q[int(x[1:])] for x in t[1:] if x.startswith('q')]
        if op=='HMR':
            m=int(t[-1][1:]);masks[m]=builder.alloc_bits(1)
            builder.hmr(km.array(ws),masks[m]);continue
        guard=int(t[-1][1:]) if 'if' in t else None
        if guard is not None:builder.push_condition(masks[guard][0])
        getattr(builder,op.lower())(*ws)
        if guard is not None:builder.pop_condition()
    for m in masks.values():builder.free(m)
    builder.free(work)
def replace_norm_inverse(builder,child,norm,delta,erase_norm,km):
    temporary=builder.alloc_qubits(6)
    inverse_xor(builder,child,temporary,km)
    builder.swap(child,temporary)
    erase_norm(builder,norm[:6],norm[6:],temporary,delta)
    builder.free(temporary)
