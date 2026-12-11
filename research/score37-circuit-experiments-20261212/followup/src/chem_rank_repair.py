"""Fit a lower-rank factorization against the fixed-angle official residuals."""

from argparse import ArgumentParser
import json
from pathlib import Path
import shutil
import sys

import numpy as np
from scipy.optimize import linear_sum_assignment


class Model:
    def __init__(self, inputs, vectors, shape, cost_scale):
        n = inputs.num_orbitals
        self.n = n
        self.r, self.b, self.c = shape
        self.cost_scale = cost_scale
        self.split = int(np.prod(shape))
        self.qrom = vectors[:n]
        basis = vectors[n:].reshape(self.r, self.b, n)
        self.d = (basis[..., :, None] * basis[..., None, :]).reshape(self.r, self.b, n*n)
        self.constant_h1 = (inputs.ref["h1_thc"] - 0.5 * inputs.ref["electrons"] * inputs.S
                            + inputs.beta_1 * np.eye(n))
        self.constant_gap = inputs.energy_upper - inputs.ref["ecore"] + inputs.ref["electrons"] * inputs.beta_1
        target = inputs.ref["tei"].copy()
        diagonal = np.arange(n)
        target[:, :, diagonal, diagonal] += 0.5 * inputs.S[:, :, None]
        target[diagonal, diagonal, :, :] += 0.5 * inputs.S[None, :, :]
        self.target = target.reshape(n*n, n*n)

    def split_params(self, v):
        return v[:self.split].reshape(self.r,self.b,self.c), v[self.split:].reshape(self.r,self.c)

    def evaluate(self, v, gradient=False):
        n = self.n
        w, offsets = self.split_params(v)
        x = w.transpose(0,2,1) @ self.d
        flat = x.reshape(-1,n*n)
        h1 = self.constant_h1 - (offsets.ravel() @ flat).reshape(n,n)
        ev, evec = np.linalg.eigh(h1)
        qrom_indices, ideal_indices = linear_sum_assignment(-np.abs(self.qrom @ evec))
        qrom = self.qrom[qrom_indices[np.argsort(ideal_indices)]]
        r1 = (qrom.T * ev) @ qrom - h1
        error1 = np.linalg.norm(r1)
        r2 = flat.T @ flat - self.target
        error2 = np.linalg.norm(r2.ravel())
        sum2 = offsets + w.sum(axis=1)
        norm2 = np.abs(w).sum(axis=1) + np.abs(sum2)
        lambda1 = np.abs(ev).sum()
        lam = lambda1 + 0.25 * np.square(norm2).sum()
        gap = self.constant_gap + lambda1 - ev.sum() + 0.5 * np.square(offsets).sum()
        eff = np.sqrt(max(0, gap * (2 * lam - gap)))
        numbers = np.array([error1,error2,gap,eff * self.cost_scale])
        info = dict(error_1=float(error1), error_2=float(error2), E_gap=float(gap),
                    Lambda=float(lam), lambda_eff=float(eff), score=float(numbers[3]))
        if not gradient:
            return numbers, info

        def h1_change(g):
            dw = -(self.d @ g.ravel())[...,None] * offsets[:,None,:]
            do = -(x @ g.ravel())
            return dw, do

        def join(dw, do):
            return np.r_[dw.ravel(), do.ravel()]

        sensitivity = np.einsum("ij,jk,ik->i", qrom, r1, qrom)
        valid = ((evec * sensitivity) @ evec.T - r1) / error1
        d1 = join(*h1_change(valid))
        dr2 = (flat @ r2).reshape(self.r,self.c,n*n)
        d2 = join((2/error2) * (self.d @ dr2.transpose(0,2,1)), np.zeros_like(offsets))
        dw, do = h1_change((evec * (np.sign(ev)-1)) @ evec.T)
        dg = join(dw, do + offsets)
        dw, do = h1_change((evec * np.sign(ev)) @ evec.T)
        dh2do = 0.5 * norm2 * np.sign(sum2)
        dl = join(dw + dh2do[:,None,:] + 0.5*norm2[:,None,:]*np.sign(w), do + dh2do)
        de = self.cost_scale * (gap*dl + (lam-gap)*dg)/eff
        return numbers, info, np.stack((d1, d2, dg, de))


def fit(model, seed, target, iterations, method):
    normalizers = np.array([0.02,0.02,3.914898,242778329.13144565])
    v = seed.copy()
    trail = []
    for step in range(iterations):
        numbers, stats, jac = model.evaluate(v, gradient=True)
        residual = (numbers-target) / normalizers
        residual[3] = max(0, residual[3])
        # Use absolute gap proximity since the fixed floor gives the best score.
        loss = np.linalg.norm(np.r_[np.maximum(residual[:2],0),residual[2:]])
        trail.append(dict(iteration=step, constraint_distance=float(loss), **stats))
        print(json.dumps(trail[-1]),flush=True)
        if (numbers[0] <= target[0] and numbers[1] <= target[1]
                and abs(numbers[2]-target[2])<1e-7 and numbers[3] <= target[3]):
            break
        active = slice(None) if np.isfinite(target[3]) else slice(0,3)
        gradients = (jac / normalizers[:,None])[active]
        metric = np.clip(abs(v), 2e-5, 0.08)
        scaled = gradients*metric
        if method == "steepest":
            objective = residual.copy()
            objective[:2] = np.maximum(objective[:2],0)
            g = scaled.T @ objective[active]
            direction = -g * metric * (loss**2 / max(np.dot(g,g),1e-20))
        else:
            u,s,vt = np.linalg.svd(scaled, full_matrices=False)
            direction = -(vt.T @ ((u.T @ residual[active])/np.maximum(s,1e-12))) * metric
        accepted = False
        for factor in np.exp2(-np.arange(11,dtype=np.float64)):
            trial = v + factor*direction
            probe, _ = model.evaluate(trial)
            delta = (probe-target) / normalizers
            loss_trial = np.linalg.norm(np.r_[np.maximum(delta[:2],0),delta[2],max(0,delta[3])])
            if loss_trial < loss:
                v = trial
                accepted = True
                break
        if not accepted:
            print(json.dumps({"no_descent_step":step,"gradient":(jac @ direction).tolist(),
                              "trial_delta":(probe-numbers).tolist()}),flush=True)
            break
    return v, trail


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("parent",type=Path)
    parser.add_argument("seed",type=Path)
    parser.add_argument("candidate",type=Path)
    parser.add_argument("verifiers",type=Path)
    parser.add_argument("--iterations",type=int,default=15)
    parser.add_argument("--method",choices=("gauss-newton","steepest"),default="gauss-newton")
    args=parser.parse_args()
    sys.path.insert(0,str(args.verifiers))
    from dfthcsos import verify as judge
    from dfthcsos.scoreinfra import dfthc_math as math

    factor = args.parent/"submission.npz"
    inputs = judge.load_inputs(factor)
    with np.load(factor,allow_pickle=False) as src:
        data = {k:src[k] for k in src.files}
    vectors = math.reconstruct_u_vectors(data["angle_words"]/64.0,data["tree_edges"])
    vectors /= np.linalg.norm(vectors,axis=1,keepdims=True)
    with np.load(args.seed,allow_pickle=False) as src:
        shape=src["w"].shape
        values=np.r_[src["w"].ravel(),src["offsets"].ravel()]
    resources=judge.heuristic_costs(inputs.num_orbitals,*shape,7)
    scale=(resources["toffoli"]+6370)*(resources["qubits"]+35)
    target=np.array([0.02-1e-7,0.02-1e-7,judge.E_GAP_FLOOR+2e-7,242778329.13144565-10.0])
    model=Model(inputs,vectors,shape,scale)
    staged=target.copy()
    staged[3]=float("inf")
    values, trail = fit(model,values,staged,args.iterations,args.method)
    final, metrics = model.evaluate(values)
    if final[3] > target[3]:
        values, extra=fit(model,values,target,args.iterations,args.method)
        trail.extend(extra)
        final, metrics=model.evaluate(values)
    args.candidate.mkdir(parents=True,exist_ok=True)
    record=dict(rank=shape[2],total_qubits=resources["qubits"]+35,total_toffoli=resources["toffoli"]+6370,
                final_metrics=metrics,steps=trail)
    (args.candidate/"rank-fit.json").write_text(json.dumps(record,indent=2)+"\n")
    print(json.dumps(metrics),flush=True)
    w, offsets=model.split_params(values)
    np.savez_compressed(args.candidate/"coefficients.npz",w=w,offsets=offsets)
    if (final[0] > judge.ERROR_1_THRESHOLD or final[1] > judge.ERROR_2_THRESHOLD
            or final[2] <= judge.E_GAP_FLOOR or final[3] > target[3]):
        return
    data.update(W=w,H2_I=offsets+w.sum(axis=1))
    for tape in args.parent.glob("angle_k_*.kmb"):
        shutil.copy2(tape,args.candidate/tape.name)
    np.savez_compressed(args.candidate/"submission.npz",**data)


if __name__ == "__main__":
    main()
