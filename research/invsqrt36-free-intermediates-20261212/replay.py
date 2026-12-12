"""Check five incomplete 20-wire embeddings on 768 words.
The outstanding B1 sign is deliberately checked, not removed.
"""
from place import *
import sym

def check_paths():
    orig=sym.N,sym.ALL,sym.ONE
    sym.N=len(data);sym.ALL=one;sym.ONE=sym.scalar(one)
    for i,k in K.items():
        ops=json.loads(Path('paths.json').read_text())[i]
        pre,q,vals,post,mapping=place(ops,k)
        st=sym.State();st.q=[{}for j in range(36)]
        for j,t in enumerate(lt.INPUT[1:],1):st.q[t]=sym.scalar(X[j])
        st.apply(pre,True)
        assert not st.sign and not st.rot
        assert all(st.q[q[j]]==sym.scalar(vals[j])for j in range(1,len(q)))
        assert all(not st.q[t]for t in range(36)if t not in q)
        st.apply([f'HMR q{q[-1]} b2107']+post+lt.finish(mapping),True)
        assert len(set(st.hmr))==len(st.hmr)
        assert st.sign=={frozenset(['coin_b2107']):B[1]} and not st.rot
        assert all(st.q[t]==sym.scalar(Y[j])for j,t in enumerate(lt.INPUT[1:],1))
        assert all(not st.q[t]for t in range(36)if t not in lt.INPUT)
        assert sum(g.startswith(('CCX','CCZ','CSWAP'))for g in pre+post)==11
        print(i,'PASS 768 words incl all HMR histories. 11 paid. Only sign remaining is b2107 * B1.')
    sym.N,sym.ALL,sym.ONE=orig
if __name__=='__main__':check_paths()
