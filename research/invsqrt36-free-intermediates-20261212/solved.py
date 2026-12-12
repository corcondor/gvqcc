"""20-wire three-row substitution. Original InvSqrt Syed Asad Ali."""
from place import *

def complete(ops):
    pre,q,vals,post,mapping=place(ops,1925)
    t=q.pop();w=vals.pop()
    assert w==B[1]
    seq=[];aux=[]
    def mask(k):return [q[h]for h in inds(k)]
    for a,b in [(8,16),(32,32792),(64,119388)]:
        p=sorted(set(lt.PHYS)-set(q)-{t})[0]
        seq+=lt.product(mask(a),mask(b),p)
        vals.append(lin(vals,a)&lin(vals,b));q.append(p);aux.append(p)
    a,b,c=8320,99064,132000
    seq+=lt.controlled([mask(a),mask(b),mask(c)],'CCZ')
    seq+=lt.correct(dict(zip(q[1:],vals[1:])),w^(lin(vals,a)&lin(vals,b)&lin(vals,c)))
    seq+=erase(vals,q,len(q)-len(aux),2108)
    return pre+[f'HMR q{t} b2107']+lt.guard(2107,seq)+post,mapping

if __name__=='__main__':
    import sym
    ops=json.loads(Path('paths.json').read_text())[293]
    gates,mapping=complete(ops)
    gates+=lt.finish(mapping)
    sym.N=len(data);sym.ALL=one;sym.ONE=sym.scalar(one)
    st=sym.State();st.q=[{}for j in range(36)]
    for j,t in enumerate(lt.INPUT[1:],1):st.q[t]=sym.scalar(X[j])
    st.apply(gates,True)
    assert not st.sign and not st.rot and len(st.hmr)==len(set(st.hmr))
    assert all(st.q[t]==sym.scalar(Y[j])for j,t in enumerate(lt.INPUT[1:],1))
    assert all(not st.q[t]for t in range(36)if t not in lt.INPUT)
    print('PASS 768 words, all measurement histories, all wires incl auxiliary restored. Gates',len(gates))
    Path('winning.ops').write_text('\n'.join(gates)+'\n')
