"""Assignment certificates and controlled four-corner experiments with fixed spectra."""
import hashlib, json, sys
from itertools import combinations
from physics import V, ho, assign, order0
from exchange import graph, Fraction, np

def assignment(M,e,T,p):
    A=abs(V@T)[:,p]
    u,adj,low=graph(A)
    n=len(p)
    assert np.array_equal(p,order0)
    assert low
    rho=min(Fraction(h,2*len(t)*u) for t,h,_ in low)
    assert 0<rho<Fraction(1,1000*2*n)
    def force(moves):
        q=p.copy()
        for t in moves:q[t]=np.roll(p[t],-1)
        return float(np.linalg.norm((V.T*e[q])@V-M))
    rows=[dict(cycle=t,integer_slack=h,rectangle_numerators=r,slack=h/u,
             radius=h/(2*len(t)*u),error_1_if_forced=force([t])) for t,h,r in low]
    sets=[]
    for k in range(1,len(low)+1):
        for ms in combinations(range(len(low)),k):
            moves=[low[i][0] for i in ms]
            flat=sum(moves,[])
            if len(flat)==len(set(flat)):
                sets.append(dict(cycle_indices=ms,error_1_if_forced=force(moves)))
    return dict(overlap_le_f64_sha256=hashlib.sha256(A.astype('<f8').tobytes()).hexdigest(),
        assignment=p.tolist(),integer_denominator=u,slack_cutoff='1/1000',
        vertices=n,arcs=n*(n-1),short_arcs=[[i,j] for i,r in enumerate(adj) for j in r],
        cycles=rows,sharp_entrywise_radius=str(rho),radius=float(rho),
        error_1=force([]),disjoint_forced=sets)

def second_order(M,e,p):
    a=e[p]
    K=(V@V.T)**2
    Y=(V.T*a)@V-M
    z=(V@Y*V).sum(1)
    i,j=np.triu_indices(len(a),1)
    d=a[j]-a[i]
    change=2*d*(z[i]-z[j])+d*d*(K[i,i]+K[j,j]-2*K[i,j])
    extreme={}
    count=benefit=crossing=0
    for t,(s,b) in enumerate(zip(i,j)):
        R=np.arange(t+1,len(i))
        R=R[(i[R]!=s)&(j[R]!=s)&(i[R]!=b)&(j[R]!=b)]
        if len(R)==0:continue
        k,l=i[R],j[R]
        rect=K[s,k]-K[s,l]-K[b,k]+K[b,l]
        mixed=2*d[t]*d[R]*rect
        total=change[t]+change[R]+mixed
        count+=len(R)
        benefit+=int(np.count_nonzero(total<0))
        crossing+=int(np.count_nonzero((total<0)&(change[t]>=0)&(change[R]>=0)))
        for name,r,values in (('largest_absolute_interaction',np.argmax(abs(mixed)),abs(mixed)),
                              ('best_pair',np.argmax(-total),-total)):
            score=float(values[r])
            if name not in extreme or extreme[name]['score']<score:
                extreme[name]=dict(score=score,moves=[[int(s),int(b)],[int(k[r]),int(l[r])]],
                    rectangle=float(rect[r]),mixed=float(mixed[r]),delta_squared_error=float(total[r]))
    assert count==3*len(a)*(len(a)-1)*(len(a)-2)*(len(a)-3)//24
    for row in extreme.values():
        del row['score']
        corners=[]
        for m in range(4):
            q=p.copy()
            for bit,(s,b) in enumerate(row['moves']):
                if m&(1<<bit):q[s],q[b]=q[b],q[s]
            corners.append(float(np.linalg.norm((V.T*e[q])@V-M)**2))
        mixed=corners[0]-corners[1]-corners[2]+corners[3]
        assert np.isclose(mixed,row['mixed'],rtol=1e-9,atol=1e-12)
        assert np.isclose(corners[3]-corners[0],row['delta_squared_error'],rtol=1e-9,atol=1e-12)
        row.update(squared_errors_00_10_01_11=corners,direct_mixed=mixed,walsh_coefficient=mixed/4)
    return dict(swaps=len(i),swaps_lowering_error=int(sum(change<0)),disjoint_swap_pairs=count,
        pairs_lowering_error=benefit,pairs_lowering_error_with_neither_single_lowering=crossing,**extreme)

def official_matrix(path):
    from dfthcsos import verify
    from dfthcsos.scoreinfra import dfthc_math as m
    a=verify.load_inputs(path)
    with np.load(path,allow_pickle=False) as arr:
        v=m.reconstruct_u_vectors(arr['angle_words']/64,arr['tree_edges'])
    ov,u=m.split_u_vectors(v/np.linalg.norm(v,axis=1,keepdims=True),a.w)
    assert np.array_equal(V,ov)
    X=m.reconstruct_x(u,a.w)
    X=np.tril(X)+np.swapaxes(np.tril(X,k=-1),-1,-2)
    h=a.ref['oei']-0.5*np.einsum('prrq->pq',a.ref['tei'])
    return m.build_h1_prime(h,a.S,a.beta_1,a.ref['electrons'],a.W,X)

def audit(path):
    with np.load(path,allow_pickle=False) as a:
        x=np.concatenate((a['W'],(a['H2_I']-a['W'].sum(1))[:,None]),axis=1)
    model=ho(x)
    local=assignment(model,*assign(model))
    M=official_matrix(path)
    e,T,p=assign(M)
    return dict(certificate=assignment(M,e,T,p),interaction=second_order(M,e,p),
                model_radius=local['radius'],matrix_roundoff_max=float(np.max(abs(model-M))))
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    print(json.dumps(audit(sys.argv[1]),indent=2))
