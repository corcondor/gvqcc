"""Use an erased q9 as the fourth scratch line in 17 compact36 adders.
The caller handles HMR of q9, restoration of its original value and phase.
Indices are zero-based without the 23 lines of register declarations.
Adapted from Syed Asad Ali's compact36 derivative and debt/extra_line.py.
"""
T0,T1 = 8735,11034

def patches(s):
    assert s[8734]=='X q9' and s[T1]=='CX q9 q23'
    assert all('q9' not in row.split() for row in s[T0:T1])
    # The 5- and 6-product adders retain a carry instead of
    # measuring and conditionally recomputing it (each saves 1/2).
    for i,m,n in [(8818,1721,603),(8901,1725,599)]:
        k=s.index(f'HMR q30 b{n}',i)
        assert s[i+1]==f'HMR q14 b{m}' and s[k]==f'HMR q30 b{n}'
        yield i,k+14,(['SWAP q14 q9']+s[i+3:k+1]+['SWAP q14 q9']+
                      [s[k+1]]+s[k+4:k+9]+s[i:i+3])
    # The two 7-product adders park the initial carry so that a
    # two-gate recomputation becomes one gate when needed.
    yield 8990,9082,(['SWAP q14 q9']+s[8994:9050]+['SWAP q14 q9']+
                     [s[9050]]+s[9057:9074]+['POP_CONDITION']+
                     ['CX q4 q3','X q3']+s[8990:8996])
    yield 9120,9215,(['SWAP q14 q9']+s[9123:9153]+s[9175:9191]+
                     ['SWAP q14 q9','HMR q30 b589']+s[9194:9210]+s[9120:9123])
    # Thirteen 8-product adders. Retain p1,p3,p5 and directly pay
    # for three CCZ gates, each conditioned on its fair measurement.
    for j,i in enumerate([9235]+list(range(9369,10910,140))):
        m=2201+12*j
        a=s.index(f'HMR q15 b{m}')
        b=s.index(f'HMR q30 b{m+2}')
        e=next(k for k in range(b,len(s)) if s[k].startswith('CX q16 q'))
        u=next(y.split()[2] for y in s[i:a] if y.startswith('CCX q16 '))
        r=s[i].split()[2]
        x=s[i+1].split()[1]
        v=s.index(f'PUSH_CONDITION if b{m+2}',b)
        k=next(k for k in range(v,e) if s[k].startswith('CZ q21 q'))
        q=['SWAP q15 q9']+s[a+1:b+1]+[s[v]]+[y.replace('q15','q9') for y in s[k:k+7]]+[
          'POP_CONDITION',f'HMR q9 b{m}',f'PUSH_CONDITION if b{m}',f'CZ q16 {u}',
          f'CZ {x} {u}',f'CCZ q35 {r} {u}',f'Z {x}',f'CZ q35 {r}']
        if j: q.extend([f'Z {u}','NEG'])
        q.append('POP_CONDITION')
        assert s[e-1]=='POP_CONDITION'
        yield a,e,q

def borrow(s):
    out=[]
    cur=T0
    for a,e,q in patches(s):
        assert cur<=a<e<=T1
        out.extend(s[cur:a]);out.extend(q)
        cur=e
    return out+s[cur:T1]
