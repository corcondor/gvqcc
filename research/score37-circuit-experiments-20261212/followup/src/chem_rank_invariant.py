"""Refit rank 44 with the original one-body matrix and SOS gap held fixed."""

from argparse import ArgumentParser
import json
from pathlib import Path
import shutil
import sys

import numpy as np
from scipy.optimize import minimize

from chem_rank_repair import Model


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("parent",type=Path)
    parser.add_argument("seed",type=Path)
    parser.add_argument("candidate",type=Path)
    parser.add_argument("verifiers",type=Path)
    parser.add_argument("--iterations",type=int,default=28)
    parser.add_argument("--whiten",action="store_true")
    args=parser.parse_args()
    sys.path.insert(0,str(args.verifiers))
    from dfthcsos import verify as judge
    from dfthcsos.scoreinfra import dfthc_math as math

    factor=args.parent/"submission.npz"
    inputs=judge.load_inputs(factor)
    with np.load(factor,allow_pickle=False) as src:
        data={k:src[k] for k in src.files}
    vectors=math.reconstruct_u_vectors(data["angle_words"]/64.0,data["tree_edges"])
    vectors/=np.linalg.norm(vectors,axis=1,keepdims=True)
    with np.load(args.seed,allow_pickle=False) as src:
        w,offsets=src["w"],src["offsets"]

    def project(delta):
        return delta - ((delta @ offsets[...,None]) * normalized[:,None,:])

    # Preserve W_r @ offset_r and ||offset_r|| for every rho. These fix h1_prime
    # and E_gap even though the two-body Gram tensor may be refitted.
    offsets *= (np.linalg.norm(inputs.W,axis=1)/np.linalg.norm(offsets,axis=1))[:,None]
    normalized=offsets/np.square(offsets).sum(axis=1)[:,None]
    product=inputs.w@inputs.W[...,None]
    base=w+(product-w@offsets[...,None])*normalized[:,None,:]
    resources=judge.heuristic_costs(inputs.num_orbitals,*w.shape,7)
    scale=(resources["toffoli"]+6370)*(resources["qubits"]+35)
    model=Model(inputs,vectors,w.shape,scale)
    initial_parameters=np.r_[base.ravel(),offsets.ravel()]
    _, initial=model.evaluate(initial_parameters)
    print(json.dumps(dict(initial=initial)),flush=True)

    def inverse_root(a):
        eigenvalues, bases = np.linalg.eigh(a)
        inverse_scale = 1 / np.sqrt(np.maximum(eigenvalues, 0.01))
        return (bases * inverse_scale[:, None, :]) @ bases.transpose(0, 2, 1)

    if args.whiten:
        left=inverse_root(model.d@model.d.transpose(0,2,1))
        x=base.transpose(0,2,1)@model.d
        right=inverse_root(x@x.transpose(0,2,1))

    def params(delta):
        coordinates=(delta*weightings).reshape(base.shape)
        if args.whiten:
            coordinates=left@coordinates@right
        return base + project(coordinates)

    def sample(delta, norm_weight):
        w=params(delta)
        x=(w.transpose(0,2,1) @ model.d).reshape(-1, model.n**2)
        r=x.T @ x - model.target
        error2_squared=float(np.dot(r.ravel(),r.ravel()))
        y=(x @ r).reshape(model.r,model.c,-1)
        derivative=2*(model.d @ y.transpose(0,2,1))
        shifted=offsets+w.sum(axis=1)
        norms=np.abs(w).sum(axis=1)+np.abs(shifted)
        lambda_h2=0.25*float(np.square(norms).sum())
        derivative+=0.5*norm_weight*norms[:,None,:]*(np.sign(w)+np.sign(shifted)[:,None,:])
        stats=dict(error_2=float(np.sqrt(error2_squared)),lambda_h2=lambda_h2)
        derivative=project(derivative)
        if args.whiten:
            derivative=left@derivative@right
        return 0.5*error2_squared+norm_weight*lambda_h2,derivative.ravel()*weightings,stats

    weightings=np.full(base.size,0.035) if args.whiten else np.clip(np.abs(base).ravel(),0.002,0.1)
    trails=[]
    result=None
    values=np.zeros(base.size)
    args.candidate.mkdir(parents=True,exist_ok=True)
    for phase,norm_weight in enumerate((0.0, 2e-7, 1e-6)):
        stage=[]

        def objective(v):
            nonlocal last
            loss, deriv, last=sample(v,norm_weight)
            return loss,deriv

        def callback(v):
            row=dict(stage=phase, iteration=len(stage)+1,**last)
            stage.append(row)
            print(json.dumps(row),flush=True)
            if last["error_2"] < 0.01999995:
                xx=np.r_[params(v).ravel(),offsets.ravel()]
                _, verified=model.evaluate(xx)
                if verified["score"] < 242778319.13144565:
                    raise StopIteration

        last={}
        found=minimize(objective,values,method="L-BFGS-B",jac=True,callback=callback,
                       options=dict(maxiter=args.iterations,maxls=15,ftol=1e-13,gtol=2e-9,maxcor=8))
        values=found.x
        changed=params(values)
        _,stats=model.evaluate(np.r_[changed.ravel(),offsets.ravel()])
        trails.append(dict(norm_weight=norm_weight,steps=stage,final=stats))
        print(json.dumps(dict(phase=phase,final=stats)),flush=True)
        if (stats["error_2"]<=judge.ERROR_2_THRESHOLD and stats["error_1"]<=judge.ERROR_1_THRESHOLD
                and stats["E_gap"]>judge.E_GAP_FLOOR and stats["score"]<242778319.13144565):
            result=changed
            break
    np.savez_compressed(args.candidate/"coefficients.npz",w=params(values),offsets=offsets)
    record=dict(initial=initial,stages=trails,whitened=args.whiten,accepted_for_circuit_verification=result is not None,
                product_drift=float(np.max(np.abs(params(values)@offsets[...,None]-product))),
                offset_square_sum_drift=float(np.square(offsets).sum()-np.square(inputs.W).sum()))
    (args.candidate/"rank-invariant.json").write_text(json.dumps(record,indent=2)+"\n")
    if result is None:
        return
    data.update(W=result,H2_I=offsets+result.sum(axis=1))
    np.savez_compressed(args.candidate/"submission.npz",**data)
    for tape in args.parent.glob("angle_k_*.kmb"):
        shutil.copy2(tape,args.candidate/tape.name)


if __name__=="__main__":
    main()
