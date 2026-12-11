"""Actual mixed family, with complete formalized coordinate span compression."""
from candidate import *
from audit_delta import audit_one

def exact_channel_basis(C):
    rows=[packed(C[:,:,o].flatten()) for o in range(C.shape[-1])]
    _, coefficient=rank_factor(rows)
    ids=[]
    # The first appearance of each pivot is a singleton new coefficient bit.
    for j,c in enumerate(coefficient):
        if c.bit_length()>len(ids):
            assert c==1<<len(ids)
            ids.append(j)
    directions=[sum(1<<j for j,c in enumerate(coefficient) if c>>i&1) for i in range(len(ids))]
    return C[:,:,ids],directions

def lift(t,s):
    a,b,c,d,mask=t
    result=0
    for i,part in enumerate(s):
        if mask>>i&1:result^=part
    return a,b,c,d,result

def run_variant(source, out):
    npz=source/'submission.npz'
    assert sha(npz.read_bytes())==PARENT
    a=np.load(npz);w=a['angle_words']
    d=w^np.pad(w[:,:-5],((0,0),(5,0)))
    out.mkdir(parents=True,exist_ok=True)
    result={'factorization_sha256':PARENT,'gates_by_bank':[],'validation':[]}
    circuits=[]
    for k in range(15):
        delta=d[:,5*k:5*(k+1)]
        C=anf_tensor(delta,7,M)
        Z,S=exact_channel_basis(C)
        sparse=choose_channels(Z,8)
        ts=[lift(v,S) for v in plan(Z,sparse)]
        assert np.array_equal(mixed_of(ts,C.shape[0]-1,C.shape[1]-1,C.shape[2]),C[1:,1:,:])
        p=out/f'angle_k_{k}.kmb'
        c,h=materialize(build_circuit(delta,ts,11,7,M),p)
        cmp=audit_one(p,w,k)
        assert np.array_equal(cmp.pop('delta'),delta)
        st=c.operation_statistics()
        result['gates_by_bank'].append(dict(bank=k,q=c.num_qubits,ccx=st.num_toffoli_like,
             ops=st.num_instructions,KMB_SHA256=h,original_width=C.shape[-1],
             basis_width=len(S),sparse_indices=sparse,independent_all_address=cmp))
        circuits.append(c)
        print('BANK',k,c.num_qubits,st.num_toffoli_like,len(S),len(sparse),flush=True)
    for salt in ('','notebook-verification'):
        ans=verify(circuits,npz,a['tree_edges'],salt=salt)
        result['validation'].append(dict(salt=salt,receipt=ans))
        print('VALIDATED',json.dumps(result['validation'][-1]),flush=True)
    (out/'receipt.json').write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--parent',type=Path,default=ROOT)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    run_variant(args.parent,args.out)
