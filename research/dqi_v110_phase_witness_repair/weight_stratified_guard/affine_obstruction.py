"""Four-point affine obstruction on the same legal weight and locator."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import kickmix as km
from adjoint_native import execute,v
from bridge import H,fir

def rankbits(rows):
    piv={}
    for row in rows:
        a=int.from_bytes(np.packbits(row,bitorder='little').tobytes(),'little')
        while a:
            j=a.bit_length()-1
            if j not in piv:
                piv[j]=a
                break
            a^=piv[j]
    return len(piv)

def run(tape,n,seed,fixed_mask=False):
    rng=np.random.default_rng(seed)
    sp=v.ProblemSpecDQI.benchmark_instance();gf=v.FieldTables(km.GF2Field(12))
    xs=[]; es=[]; ps=[]
    for _ in range(n):
        pos=rng.choice(4095,size=17,replace=False)
        a,b,c=rng.integers(1,4096,size=(3,17),dtype=np.int64)
        c=np.where((a^b^c)==0,c%4095+1,c)
        d=a^b^c
        assert a.all() and b.all() and c.all() and d.all()
        e=rng.integers(0,4096,size=4095,dtype=np.int64)
        row=np.arange(1,71)[:,None]
        for vals in [a,b,c,d]:
            xs.append(np.bitwise_xor.reduce(gf.antilog[(gf.log[vals][None,:]+row*pos[None,:])%4095],axis=1))
            es.append(e)
            ps.append(sum(int(x).bit_count() for x in vals&e[pos])%2)
    m=896
    extra_s,extra_e,extra_p=v.sample_shots(sp,gf,np.random.default_rng(seed+2),m,np.eye(36)[17])
    xs.extend(extra_s);es.extend(extra_e);ps.extend(extra_p)
    x=v.to_bits(np.asarray(xs),12)
    if fixed_mask:
        # This test reads only qubit values; expected phases are intentionally
        # not asserted when overwriting the original per-lane masks.
        one=np.random.default_rng(seed+17).integers(0,4096,size=(1,4095),dtype=np.int64)
        es=np.repeat(one,len(xs),axis=0)
    c=v.to_bits(np.asarray(es),12)
    phase=np.zeros(len(xs),dtype=bool) if fixed_mask else np.asarray(ps,dtype=bool)
    assert not np.bitwise_xor.reduce(x[:,:4*n].reshape(840,n,4),axis=2).any()
    j=execute(tape,x,[('affine',seed+1,c,phase)],(3131123,))['affine']
    assert j[0]['guard'].all()
    diff=j[-1]['syndrome']^x
    errors=diff.any(axis=0)
    dw=(diff.reshape(70,12,-1)*(1<<np.arange(12))[None,:,None]).sum(axis=1).T
    annih=[not any(fir(H,list(map(int,w)))) for w in dw]
    ghost_squares=np.bitwise_xor.reduce(diff[:,:4*n].reshape(840,n,4),axis=2)
    mismatch=ghost_squares.sum(axis=0)
    ghost_rank=rankbits(ghost_squares[:48].T)
    syndrome_difference_rank=rankbits((x[:,1:]^x[:,:1]).T)
    assert ghost_rank==48 and syndrome_difference_rank==840
    assert all(annih)
    with tape.open('rb') as f:sha=hashlib.file_digest(f,'sha256').hexdigest()
    return dict(scope='native unmodified #385, legal same-locator weight-17 affine test',
        sha256=sha,seed=seed,fixed_public_mask=fixed_mask,quartets=n,all_value_failures=int(errors.sum()),
        annihilator_successes=int(sum(annih)),total_lanes=4*n+m,
        ghost_square_seed_rank=ghost_rank,syndrome_difference_rank=syndrome_difference_rank,
        rules_out_fixed_affine_full_output_repair=True,number_affine=int((mismatch==0).sum()),
        min_mismatching_bits=int(mismatch.min()),max_mismatching_bits=int(mismatch.max()))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('kmb',type=Path);p.add_argument('--quartets',type=int,default=64);p.add_argument('--seed',type=int,default=202611290528);p.add_argument('--fixed-mask',action='store_true');a=p.parse_args()
    print(json.dumps(run(a.kmb,a.quartets,a.seed,a.fixed_mask),indent=2))
