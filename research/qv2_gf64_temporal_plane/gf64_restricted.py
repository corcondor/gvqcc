# SPDX-License-Identifier: Apache-2.0
# Derived from corcondor/gvqcc #496; QV2 upstream attribution retained.
import base64,hashlib,zlib,json
SHA='050ad803cb4f739b0a8c0a3bb1b5f90a37731993a999b4829e93b51b35e45761'
DATA="eNqVV8luGzEMvfsrBv4CLdQyxyA12h7aBkmAFr4EMbogh7aIm0v/vh6NuEjiBOjFeOL2SEqiNVc3N4ePbx7uPz3cHt6+v7s/3E7PZjqb3ZWisFsKt6XwWwrYUoRFQcuzmfa/fp9/7lXbOJ2tqkhbirylmLcU1mxq7KbGLRouwk77r0/nl78PL4/nH99e/ux311+Wbj47BH539/nqZulXlbnLNiCwCKAAjyoy9kIVaqSAMkArWGgWEDBAQBUZmwubx1ACBUy0okssC5Qfo4DhLFFVrfUtvFhWQmaygko3tyu1HxROsloscC1Z8EDbCSu6TC1pPYIQq/tCvcOU9TyhNS7uRVd+ofyG8pvZKTJMDKsBsBRWKZOxKqyQ+yVMoa6jkkmtImLanEpFkVBGdGlZwiOT0JET54wqSogujhkZM/Yn415l8stEnSlCpiQyxpoxxIwhZsxmpobNFHWmqDMdc95kw4033G1DPggzweUS0dmoqDhZdrKUf4UGT0ZznoA8VhSxY5RsDYZjALeCOaRl6sIxhZwAQJ0JVFp/7Uvm0N3xmXMJsslz05AhgIhKTMxOF82LGyeaytG6/EFWwqTMBLjbnL2R13eWYmkpnJNCAmMv05hyGOqiSi2JLNcaCWV19AxVRyXJ189RU32UYv0cKQRRSWQ8ZFyCKCuM5Y9bLoa8GLCRYZL/AhWtGZNM1JY6S+keNar2r61NUvyRBTViJmiU/0+vXAhxX2JzSyz0maWyP/IvIAl517CsxQ1KAl5J1LSZjHUG5RXhxKuFRypPVB6orO1HwcLRjySDIGOdmU+yKUVlKZaWZgwnKJiWU4lKyn6ojGo14onn2teYpcfXQunQ3POLsHl3LCy8d364xLm/xK7ko1zi3J39PFKEIQ/OLI0FwFClGZ6xXjzJ+inulXmuzT054y1tsBWvj95QnS4wEpMSxF02Gw8+dTqncTq/+o+ujWkE9KhJ/UxOUiwt7X8OYKNM4vTaJC7Vv/twWxhOZncsyqfviEHgUPH1kd6Yq2D1T9PJrjpPjlY4Ik+eTk7EdsLEsT8KVh8/nfxiZ4q0QF/h9bG+6Xm5fFKxYRAay8s1MEwn2BWXRQpo5OvyiJEAeeTS8ZJ4oOUhQ1yutGE6hVJ3kQbOIHBpAV3l0iJlwIRCa0xLeSzkB6FpP5XKJe8+LWkuyg9QN9wfGD5kTf+5a8XEcbt/DtkNsA=="
def raw():
    r=zlib.decompress(base64.b64decode(DATA))
    assert hashlib.sha256(r).hexdigest()==SHA
    return r
def tape():return raw().decode().splitlines()[15:]
def mul(a,b):
    z=0
    while b:
        if b&1:z^=a
        b>>=1;a<<=1
        if a&64:a^=0x43
    return z
def emit_inverse_xor(builder,source,target,km):
    assert len(source)==len(target)==6
    f=km.GF2Field(6)
    assert all(f.mul(1<<i,1<<j)==mul(1<<i,1<<j) for i in range(6) for j in range(6)), 'GF64 representation mismatch'
    work=builder.alloc_qubits(6)
    q=list(source)+list(target)+[None]+list(work);masks={}
    for ln in tape():
        t=ln.split();op=t[0];ws=[q[int(x[1:])] for x in t[1:] if x.startswith('q')]
        assert all(x is not None for x in ws)
        if op=='HMR':
            m=int(t[-1][1:]);masks[m]=builder.alloc_bits(1);builder.hmr(km.array(ws),masks[m]);continue
        guard=int(t[-1][1:]) if 'if' in t else None
        if guard is not None:builder.push_condition(masks[guard][0])
        getattr(builder,op.lower())(*ws)
        if guard is not None:builder.pop_condition()
    for m in masks.values():builder.free(m)
    builder.free(work)
def replace_norm_inverse(builder,child,norm,delta,erase_norm,km):
    temporary=builder.alloc_qubits(6)
    emit_inverse_xor(builder,child,temporary,km)
    builder.swap(child,temporary)
    erase_norm(builder,norm[:6],norm[6:],temporary,delta)
    builder.free(temporary)
def validate():
    N=8192;F=(1<<N)-1
    old=[sum(1<<x for x in range(N) if x>>i&1) for i in range(13)]+[0]*6
    inv=[0]+[next(b for b in range(1,64) if mul(a,b)==1) for a in range(1,64)]
    want=[sum(1<<x for x in range(N) if inv[x%64]>>i&1) for i in range(6)]
    for h in range(64):
        q=old[:];p=0
        for ln in tape():
            t=ln.split();op=t[0];w=[int(x[1:]) for x in t[1:] if x.startswith('q')]
            m=int(t[-1][1:]) if ('if' in t or op=='HMR') else None
            g=F if m is None or h>>m&1 else 0
            if op=='X':q[w[0]]^=g
            elif op=='CX':q[w[1]]^=q[w[0]]&g
            elif op=='CCX':q[w[2]]^=q[w[0]]&q[w[1]]&g
            elif op=='SWAP':q[w[0]],q[w[1]]=q[w[1]],q[w[0]]
            elif op=='HMR':p^=q[w[0]]&g;q[w[0]]=0
            elif op in ('Z','CZ','NEG'):
                for i in w:g&=q[i]
                p^=g
            else:raise ValueError(op)
        assert not p
        assert all(a==b^(want[i-6] if 6<=i<12 else 0) for i,(a,b) in enumerate(zip(q,old)))
    assert sum(l.startswith('CCX ') for l in tape())==19
    print(json.dumps(dict(sha256=SHA,paid=19,hmr=6,checks=N*64,errors=0,full_dqi=False)))
if __name__=='__main__':validate()
