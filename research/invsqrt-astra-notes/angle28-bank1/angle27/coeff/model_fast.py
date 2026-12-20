"""Refit fixed-angle chemistry weights and identity offsets together.

The orbital assignment margin and incremental two-body residual follow the
Apex V5 notebook's constrained chemistry search. This implementation uses a
joint tangent in weights and native offsets and checks the official metrics.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment
from threadpoolctl import threadpool_limits

from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
from dfthcsos.verify import evaluate_words, load_inputs


class Model:
    def __init__(self, params):
        self.inp = load_inputs(params)
        w = self.inp.w.copy()
        a = self.inp.W.copy()
        self.shape = w.shape
        self.nw = w.size
        self.r, self.b, self.c = w.shape
        n = self.inp.num_orbitals
        self.v = reconstruct_u_vectors(params["angle_words"] / 64, params["tree_edges"])
        self.v /= np.linalg.norm(self.v, axis=1, keepdims=True)
        vectors = self.v[n:].reshape(self.r, self.b, n)
        self.row, self.col = np.tril_indices(n)
        self.scale = np.where(self.row == self.col, 1.0, np.sqrt(2))
        self.p = vectors[:, :, self.row] * vectors[:, :, self.col] * self.scale
        self.d = self.p.reshape(self.r * self.b, -1)
        ref = self.inp.ref
        t = ref["tei"][self.row[:, None], self.col[:, None], self.row, self.col]
        t = t * self.scale[:, None] * self.scale
        i = (self.row == self.col).astype(float)
        shift = self.inp.S[self.row, self.col] * self.scale
        t += 0.5 * (np.outer(i, shift) + np.outer(shift, i))
        x = (w.swapaxes(1, 2) @ self.p).reshape(self.r * self.c, -1)
        err = x.T @ x - t
        self.e2base = float(np.vdot(err, err))
        self.base_residual = self.blocks((self.d @ err) @ self.d.T)
        self.gram = self.d @ self.d.T
        self.base_gram = w @ w.swapaxes(1, 2)
        self.h0 = (ref["oei"] - 0.5 * np.einsum("prrq->pq", ref["tei"])
                   - 0.5 * ref["electrons"] * self.inp.S + self.inp.beta_1 * np.eye(n))
        self.gap0 = self.inp.energy_upper - ref["ecore"] + ref["electrons"] * self.inp.beta_1
        self.origin = np.r_[w.ravel(), a.ravel()]
        h = self.hamiltonian(w, a)
        eig, q = np.linalg.eigh(h)
        self.match = self.assignment(q)
        self.cmat = self.v[self.match]
        self.cusp = int(np.argmin(abs(eig)))
        self.i0 = (a + w.sum(axis=1)).ravel()
        self.pinned = np.flatnonzero(abs(self.i0) < 1e-8)
        self.ident_jac = np.zeros((len(self.pinned), self.origin.size))
        for row, index in enumerate(self.pinned):
            ses, col = np.unravel_index(index, a.shape)
            self.ident_jac[row,:self.nw].reshape(w.shape)[ses,:,col] = 1
            self.ident_jac[row,self.nw + index] = 1
        self.i0 = self.i0[self.pinned]
        overlap = abs(self.cmat @ q)
        diag = np.diag(overlap)
        margins = diag[:, None] + diag - overlap - overlap.T
        self.pairs = list(zip(*np.where(np.triu(margins < 5e-4, 1))))

    def assignment(self, q):
        rows, cols = linear_sum_assignment(-abs(self.v[:q.shape[0]] @ q))
        return rows[np.argsort(cols)]

    def blocks(self, a):
        return np.stack([a[i*self.b:(i+1)*self.b, i*self.b:(i+1)*self.b] for i in range(self.r)])

    def unpack(self, data):
        return data[:self.nw].reshape(self.shape), data[self.nw:].reshape(self.r, self.c)

    def pack_grad(self, dw, da):
        return np.r_[dw.ravel(), da.ravel()]

    def hamiltonian(self, w, a):
        pair = (w @ a[:,:,None]).ravel() @ self.d
        h = np.zeros_like(self.h0)
        h[self.row,self.col] = pair / self.scale
        return self.h0 - h - np.tril(h, -1).T

    def phase_metrics(self, data):
        w, a = self.unpack(data)
        ident = a + w.sum(axis=1)
        norms = abs(w).sum(axis=1) + abs(ident)
        h = self.hamiltonian(w, a)
        eig, q = np.linalg.eigh(h)
        e_sign = np.sign(eig)
        residual = (self.cmat.T * eig) @ self.cmat - h
        e1 = np.linalg.norm(residual)
        gap = self.gap0 + 0.5 * np.vdot(a, a) + np.sum(abs(eig)-eig)
        raw = np.sum(abs(eig)) + 0.25 * np.vdot(norms, norms)

        k = w @ w.swapaxes(1, 2) - self.base_gram
        z = (self.gram.reshape(self.r * self.b, self.r, self.b).transpose(1,0,2) @ k)
        z = z.transpose(1,0,2).reshape(self.r*self.b, self.r*self.b)
        e2sq = self.e2base + 2*np.sum(self.base_residual*k) + np.sum(z*z.T)
        e2 = np.sqrt(e2sq)

        d_norm = (q * e_sign) @ q.T
        d_gap = (q * (e_sign-1)) @ q.T
        reconstruction = np.diag(self.cmat @ residual @ self.cmat.T)
        d_e1 = ((q * reconstruction) @ q.T - residual) / e1
        d_eig = np.outer(q[:,self.cusp], q[:,self.cusp])

        def lift(derivative):
            coeff = self.p @ (derivative[self.row, self.col] * self.scale)
            return -coeff[:,:,None]*a[:,None,:], -(coeff[:,None,:] @ w).reshape(a.shape)

        dw, da = lift(d_norm)
        dn = 0.5*norms*np.sign(ident)
        dw += dn[:,None,:] + 0.5*norms[:,None,:]*np.sign(w)
        da += dn
        d_lambda = self.pack_grad(dw, da)
        dw, da = lift(d_gap)
        d_gap = self.pack_grad(dw, da+a)
        d_e1 = self.pack_grad(*lift(d_e1))
        d_eig = self.pack_grad(*lift(d_eig))
        d_e2 = self.pack_grad(2 * (self.base_residual+(z.reshape(self.r,self.b,-1) @ self.gram.reshape(self.r,self.b,-1).swapaxes(1,2))) @ w / e2, np.zeros_like(a))
        eff = np.sqrt(gap*(2*raw-gap))
        d_eff = (gap*d_lambda+(raw-gap)*d_gap)/eff

        margins = []
        margin_grads = []
        overlaps = self.cmat @ q
        for i,j in self.pairs:
            o = abs(overlaps)
            margins.append(o[i,i]+o[j,j]-o[i,j]-o[j,i])
            dq = np.zeros_like(q)
            for left,right,sign in ((i,i,1),(j,j,1),(i,j,-1),(j,i,-1)):
                dq[:,right] += sign*np.sign(overlaps[left,right])*self.cmat[left]
            source = q.T@dq / (eig[None,:]-eig[:,None]+np.eye(len(eig)))
            np.fill_diagonal(source,0)
            dh = q@((source+source.T)*0.5)@q.T
            margin_grads.append(self.pack_grad(*lift(dh)))

        values = np.r_[e1, e2, gap, eig[self.cusp], ident.ravel()[self.pinned], margins]
        jac = np.vstack([d_e1, d_e2, d_gap, d_eig, self.ident_jac, *margin_grads])
        return eff, d_eff, values, jac, self.assignment(q)


def update(args):
    source = Path(args.npz)
    params = dict(np.load(source, allow_pickle=False))
    model = Model(params)
    current = model.origin.copy()
    eff, _, values, _, _ = model.phase_metrics(current)
    report = {"source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
              "initial": {"lambda_eff": eff, "constraints": values.tolist()},
              "small_identity_indices": model.pinned.tolist(),
              "guarded_pairs": model.pairs, "steps": []}
    print(json.dumps(report), flush=True)
    fixed = len(values) - len(model.pairs)
    targets = values.copy()
    if args.repair:
        targets[0] = min(values[0], .0199999998)
    else:
        targets[0] = .019999999995
        targets[1] = .019999999995
    targets[2] = 3.91489800001
    targets[3] = values[3]
    best = values[1] if args.repair else eff
    def normalize_jac(active, g, mask):
        j = active[:,mask].copy()
        scale = np.maximum(np.linalg.norm(j,axis=1),1e-16)
        j /= scale[:,None]
        basis = j.T @ np.linalg.pinv(j @ j.T, rcond=2e-11)
        return scale, j, basis
    for sweep in range(args.rounds):
        improved = False
        eff, grad, values, full_jac, _ = model.phase_metrics(current)
        for cutoff in (3e-6, 1e-7, 2e-5, 1e-4):
            mask = np.r_[abs(current[:model.nw]) > cutoff, np.ones(current.size-model.nw,dtype=bool)]
            for guarded in (True,False) if model.pairs else (False,):
                use = np.arange(len(values) if guarded else fixed)
                if args.repair:
                    use = use[use != 1]
                scale,j,basis = normalize_jac(full_jac[use],grad,mask)
                goal = targets[use].copy()
                direction = (full_jac[1,mask] if args.repair else grad[mask]).copy()
                direction -= basis@(j@direction)
                length = np.linalg.norm(direction)
                print("tangent",sweep,cutoff,guarded,float(length),flush=True)
                if length < 1e-11:
                    continue
                direction /= length
                for size in (3e-7,1e-7,3e-8,1e-8,3e-9,1e-9):
                    trial = current.copy()
                    trial[mask] -= direction*size
                    for insertion in range(5):
                        new_eff, _, new_vals, _, rule = model.phase_metrics(trial)
                        delta = goal - new_vals[use]
                        if abs(delta).max() < 4e-13: break
                        correction = basis @ (delta/scale)
                        if np.linalg.norm(correction) > max(size*10, 1e-7): break
                        trial[mask] += correction
                    score = new_vals[1] if args.repair else new_eff
                    if (score < best - 2e-11 and new_vals[0] <= 0.02 and
                        (args.repair or new_vals[1] <= .02) and new_vals[2] > 3.914898
                        and np.array_equal(rule,model.match)):
                        current = trial
                        best = float(score)
                        report["steps"].append({"sweep":sweep, "norm":size, "cutoff":cutoff, "margin_guard":guarded,
                          "lambda_eff":new_eff, "constraints":new_vals.tolist()})
                        print("accepted",json.dumps(report["steps"][-1]),flush=True)
                        improved = True
                        break
                if improved: break
            if improved: break
        if not improved: break
    w,a = model.unpack(current)
    if report["steps"]:
        params["W"] = w
        params["H2_I"] = a+w.sum(axis=1)
        result = evaluate_words(load_inputs(params), params["angle_words"], params["tree_edges"], 7)
        report["verification"] = {k: float(result[k]) for k in ("error_1","error_2","E_gap","Lambda","lambda_eff")}
        t = 12792 if w.shape[2] == 45 else 12711
        report["verification"]["score_at_405Q"] = report["verification"]["lambda_eff"]*405*t
        np.savez_compressed(args.output, **params)
    Path(args.output).with_suffix(".json").write_text(json.dumps(report,indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("npz")
    parser.add_argument("output")
    parser.add_argument("--repair",action="store_true")
    parser.add_argument("--rounds",type=int,default=4)
    with threadpool_limits(1):
        update(parser.parse_args())

