"""A convex dual bound on the DFTHC SOS gap with the decoded basis frozen."""

from argparse import ArgumentParser
from dataclasses import replace
from hashlib import file_digest
from pathlib import Path
import json
import sys

import numpy as np
from scipy.linalg import eigvalsh
from threadpoolctl import threadpool_limits


def projected(matrix):
    vals, vecs = np.linalg.eigh(0.5 * (matrix + matrix.T))
    # Leave numerical room at both faces of the PSD interval.
    return (vecs * np.clip(vals, 1e-10, 2 - 1e-10)) @ vecs.T


def dual_bound(h, X, constant, d, iterations):
    """Maximize c-<rho,h>-||X^T rho||^2/2 over 0 <= rho <= 2I."""
    both = X.reshape(len(d), -1)
    gram = both @ both.T
    last = len(d) - 1
    lip = float(eigvalsh(gram, subset_by_index=[last, last])[0])

    def coefficient(rho):
        return both @ rho.ravel()

    def primal(z):
        hprime = h - (z @ both).reshape(h.shape)
        energy = eigvalsh(hprime)
        return float(constant + 0.5 * (z @ z) + 2 * np.maximum(-energy, 0).sum())

    def dual(rho):
        value = coefficient(rho)
        return float(constant - np.sum(rho * h) - 0.5 * (value @ value))

    eigenvalues,v = np.linalg.eigh(h - (d @ both).reshape(h.shape))
    current = projected(2 * v[:,eigenvalues<0] @ v[:,eigenvalues<0].T)
    previous = current.copy()
    best_dual, certificate = dual(current), current.copy()
    best_primal, best_z = primal(d), d.copy()
    history = []
    for j in range(iterations):
        y = current + (j/(j+3))*(current-previous)
        grad = h + (coefficient(y) @ both).reshape(h.shape)
        previous,current = current,projected(y-grad/lip)
        if j % 10 == 0 or j == iterations - 1:
            lower = dual(current)
            if lower > best_dual:
                best_dual,certificate = lower,current.copy()
            z = -coefficient(current)
            upper = primal(z)
            if upper < best_primal:
                best_primal,best_z = upper,z.copy()
            history.append([j,float(best_dual),float(best_primal)])
    lo,hi = np.linalg.eigvalsh(certificate)[[0,-1]]
    assert 0 <= lo <= hi <= 2
    assert best_dual <= best_primal+1e-9
    return best_z,certificate,dict(dual_lower_gap=best_dual,primal_upper_gap=best_primal,
                                   certificate_eigenvalues=[float(lo),float(hi)],history=history)


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("validator_root", type=Path)
    cli.add_argument("factorization", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("--iterations", type=int, default=450)
    a=cli.parse_args()
    sys.path.insert(0,str(a.validator_root/"verifiers"))
    from dfthcsos import verify
    from dfthcsos.scoreinfra import circuits,dfthc_math as math

    a.out.mkdir(parents=True,exist_ok=True)
    inputs=verify.load_inputs(a.factorization)
    family=circuits.read_circuit_family(a.factorization.parent)
    with threadpool_limits(limits=2):
        words,layout,angles_paid=circuits.recover_words_from_circuits(
            family,num_vectors=inputs.num_vectors,num_angles=inputs.num_orbitals-1,
            seed=37,shots_per_address=2)
        with np.load(a.factorization,allow_pickle=False) as data:
            assert np.array_equal(words,data["angle_words"])
            edges=data["tree_edges"]
        baseline=verify.evaluate_words(inputs,words,edges,layout.brot)
        resources=verify.resource_costs(inputs,family,layout.brot,angles_paid)

        all_rows=math.reconstruct_u_vectors(words/(1<<(layout.brot-1)),edges)
        _,u=math.split_u_vectors(all_rows,inputs.w)
        X=math.reconstruct_x(u,inputs.w)
        X=np.tril(X)+np.swapaxes(np.tril(X,k=-1),-1,-2)
        h1=inputs.ref["oei"]-0.5*np.einsum("prrq->pq",inputs.ref["tei"])
        h=math.build_h1_prime(h1,inputs.S,inputs.beta_1,inputs.ref["electrons"],
                              np.zeros_like(inputs.W),X)
        constant=inputs.energy_upper-inputs.ref["ecore"]+inputs.ref["electrons"]*inputs.beta_1
        d0=inputs.W.ravel()
        z,cert,bounds=dual_bound(h,X,constant,d0,a.iterations)
        X=X.reshape(len(d0),-1)
        floor=verify.E_GAP_FLOOR

        def along(t):
            d = (1-t)*d0+t*z
            eig = eigvalsh(h-(d @ X).reshape(h.shape))
            gap = float(constant+0.5*(d@d)+2*np.maximum(-eig,0).sum())
            L = float(np.abs(eig).sum()+math.lambda_h2(inputs.w,d.reshape(inputs.W.shape)))
            return d,gap,L,float(np.sqrt(gap*(2*L-gap))) if 0<gap<=2*L else float("inf")

        assert abs(along(0)[1]-baseline["E_gap"])<1e-8
        assert abs(along(0)[2]-baseline["Lambda"])<1e-8
        # A single dual-informed direction. Stop before either strict floor.
        def admissible(t):
            _,gap,L,_=along(t)
            return gap>floor and L>verify.LAMBDA_FLOOR
        low=0.0
        if admissible(1.0):
            low=1.0
        elif admissible(0.0):
            high=1.0
            for _ in range(40):
                mid=(low+high)/2
                if admissible(mid):
                    low=mid
                else:
                    high=mid
        d,gap,L,_=along(low)
        candidate=verify.evaluate_words(replace(inputs,W=d.reshape(inputs.W.shape)),words,edges,layout.brot)
        original=verify.passes_accuracy(baseline)
        passed=verify.passes_accuracy(candidate)
        lambda_fixed_upper=1-np.sqrt(floor*(2*baseline["Lambda"]-floor))/baseline["lambda_eff"]

    with a.factorization.open("rb") as stream:
        digest=file_digest(stream,"sha256").hexdigest()
    np.save(a.out/"dual_certificate.npy",cert)
    receipt=dict(source_factorization_sha256=digest,angle_rows=len(words),
                 angle_recovery_shots_per_address=2,baseline=baseline,baseline_accuracy_pass=original,
                 resources=resources,solver=bounds,gap_floor=floor,Lambda_floor=verify.LAMBDA_FLOOR,
                 gap_floor_margin=baseline["E_gap"]-floor,maximum_gap_only_cost_reduction=float(lambda_fixed_upper),
                 line_fraction=low,trial_gap=gap,trial_Lambda=L,trial_official_numeric=candidate,
                 trial_accuracy_pass=passed,
                 numeric_cost_reduction_fraction=1-candidate["lambda_eff"]/baseline["lambda_eff"],
                 smaller_rounded_numeric_cost=(passed and original
                                               and candidate["lambda_eff"]<baseline["lambda_eff"]))
    (a.out/"sos_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n",encoding="ascii")
    print({k:receipt[k] for k in ("baseline","gap_floor_margin","maximum_gap_only_cost_reduction",
                                 "trial_official_numeric","trial_accuracy_pass",
                                 "numeric_cost_reduction_fraction")},flush=True)
    print("Restricted gap bracket",bounds["dual_lower_gap"],bounds["primal_upper_gap"],flush=True)


if __name__=="__main__":
    main()
