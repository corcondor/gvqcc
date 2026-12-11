"""Physical FeMoCo ANGLE-family experiments in the official DFTHC-SOS format."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import shutil
import sys

import numpy as np
from scipy.optimize import brentq, linear_sum_assignment, minimize, minimize_scalar

from chemistry_qrom import save_family


def load_npz(path):
    with np.load(path,allow_pickle=False) as file:
        return {k:file[k] for k in file.files}


def channels_cost(columns):
    return np.sum(np.abs(columns).sum(axis=0)**2)/4


def mixed_channels(data):
    """Exact Householder rotations, with independent sparse/dense choices by rho."""
    traces = []
    augmented = np.concatenate((data["W"],data["H2_I"][:,None,:]),axis=1)
    current = augmented.copy()
    alternatives = []
    for rho,matrix in enumerate(augmented):
        baseline = channels_cost(matrix)
        best = None
        for row in range(len(matrix)):
            vector = matrix[row]
            length = float(np.linalg.norm(vector))
            if length==0:
                continue
            # Align a row on its largest coefficient using a single reflector.
            coordinate = int(np.argmax(np.abs(vector)))
            if np.count_nonzero(vector)==1:
                continue
            direction = vector.copy()
            direction[coordinate] += np.copysign(length,vector[coordinate])
            direction /= np.linalg.norm(direction)
            trial = matrix - 2*np.outer(matrix @ direction,direction)
            # The other components of the aligned row are mathematically zero.
            trial[row], magnitude = np.zeros_like(vector),trial[row,coordinate]
            trial[row,coordinate] = magnitude
            key = (float(channels_cost(trial)-baseline),row,coordinate)
            if best is None or key < best[0]:
                best = (key,trial)
        if best is not None:
            alternatives.append((best[0],rho,best[1]))
    if not alternatives:
        raise ValueError("Every coefficient row already has at most one nonzero")
    accepted = [x for x in alternatives if x[0][0] < -1e-9]
    forced_research_variant = not accepted
    if forced_research_variant:
        # Materialize a real sparse alternative even when the cost screen
        # finds no candidate to adopt. The dense blocks remain unchanged.
        accepted = [min(alternatives,key=lambda x:x[:2])]
    for (delta,row,column),rho,replacement in accepted:
        current[rho] = replacement
        traces.append(dict(rho=rho,sparse_row=row,retained_channel=column,lambda_h2_delta=delta))
    drift = float(np.max(np.abs(augmented@augmented.swapaxes(1,2)
                                -current@current.swapaxes(1,2))))
    if drift>=1e-11:
        raise ValueError("The orthogonal transformation changed the augmented Gram matrix")
    out = dict(data,W=current[:,:-1],H2_I=current[:,-1])
    return out,dict(reflectors=traces,augmented_gram_max_drift=drift,
                    forced_research_variant=forced_research_variant)


class RestrictedDual:
    r"""The fixed-X dual over a one-particle effect 0 <= P <= I.

    The convex part of the gap is
        f(W) = ||W||^2/2 + max_P [-2 tr(P(A - sum W_j X_j))].
    Eliminating W gives the dual objective
        -2 tr(P A) - 2 sum_j tr(P X_j)^2.
    The official shifts and the entire two-particle tensor stay pinned.
    """

    def __init__(self, inputs, words, edges, brot, math_tools):
        self.inputs = inputs
        self.tools = math_tools
        self.shape = inputs.W.shape
        self.sumw = inputs.w.sum(axis=1).ravel()
        self.absw = np.abs(inputs.w).sum(axis=1).ravel()
        self.h1 = inputs.ref["oei"]-0.5*np.einsum("prrq->pq",inputs.ref["tei"])
        vectors = math_tools.reconstruct_u_vectors(words/(1<<(brot-1)),edges)
        self.one,two = math_tools.split_u_vectors(vectors,inputs.w)
        x = math_tools.reconstruct_x(two,inputs.w)
        low = np.tril(x)
        self.x = low+np.tril(x,k=-1).swapaxes(-1,-2)
        self.n = self.h1.shape[0]
        self.flat = self.x.reshape((-1,self.n**2))
        zero = np.zeros(self.shape)
        self.a = math_tools.build_h1_prime(self.h1,inputs.S,inputs.beta_1,
                                           inputs.ref["electrons"],zero,self.x)
        self.gap_offset = inputs.energy_upper-inputs.ref["ecore"]+inputs.ref["electrons"]*inputs.beta_1

    def spectrum(self, offsets):
        h = self.a-(offsets@self.flat).reshape(self.n,self.n)
        return np.linalg.eigh(h)

    def state(self, offsets):
        eig,vec = self.spectrum(offsets)
        negative = vec[:,eig<0]
        projector = negative@negative.T
        contraction = self.flat@projector.ravel()
        primal = 0.5*(offsets@offsets)-2*eig[eig<0].sum()
        dual = -2*np.sum(projector*self.a)-2*(contraction@contraction)
        derivative = offsets+2*contraction
        return float(primal), derivative, float(dual)

    def normalization(self, offsets):
        eig,vec = self.spectrum(offsets)
        physical = offsets+self.sumw
        l2 = 0.25*np.sum((np.abs(physical)+self.absw)**2)
        sign = (vec*np.sign(eig))@vec.T
        gradient = -(self.flat@sign.ravel())+0.5*(np.abs(physical)+self.absw)*np.sign(physical)
        return float(np.abs(eig).sum()+l2),gradient

    def gap(self, offsets):
        return self.gap_offset+self.state(offsets)[0]

    def one_body_error(self,offsets):
        eig,vec = self.spectrum(offsets)
        rows,cols = linear_sum_assignment(-np.abs(self.one@vec))
        one = self.one[rows]
        selected = vec[:,cols]
        residual = (one.T*eig[cols])@one-(vec*eig)@vec.T
        error = np.linalg.norm(residual)
        weights = np.sum((one@residual)*one,axis=1)
        derivative = residual-(selected*weights)@selected.T
        return float(error),(self.flat@derivative.ravel())/max(float(error),1e-30)


def retract(model,shifted,unit,target):
    def residual(d):
        return model.gap(shifted+d*unit)-target
    low,high = -0.125,0.125
    if residual(low)*residual(high)<=0:
        return shifted+brentq(residual,low,high,xtol=1e-12)*unit
    middle = minimize_scalar(residual,bounds=(low,high),method="bounded",
                             options={"xatol":1e-9})
    if middle.fun>0:
        return None
    roots = []
    for a,b in ((low,middle.x),(middle.x,high)):
        if residual(a)*residual(b)<=0:
            roots.append(brentq(residual,a,b,xtol=1e-12))
    return shifted+min(roots,key=abs)*unit if roots else None


def fit_dual(data, inputs, brot, tools, gap_floor):
    words,edges = data["angle_words"],data["tree_edges"]
    model = RestrictedDual(inputs,words,edges,brot,tools)
    parent = inputs.W.ravel()

    def objective(x):
        value,gradient,_ = model.state(x)
        return value,gradient

    solution = minimize(objective,parent,jac=True,method="L-BFGS-B",
                        options={"maxiter":80,"ftol":1e-13,"gtol":1e-8})
    upper,_,lower = model.state(solution.x)
    initial,dlambda = model.normalization(parent)
    _,dgap,_ = model.state(parent)
    unit = dgap/np.linalg.norm(dgap)
    tangent = -dlambda+unit*(unit@dlambda)
    tangent /= max(np.linalg.norm(tangent),1e-30)
    target = gap_floor+5e-7
    choices = []
    # The unconstrained best lower bound usually violates the competition
    # floor. Compare legal, continuous changes at the floor instead.
    for step in (0.0002,0.002,0.02,0.1,0.3):
        shifted = parent+step*tangent
        offsets = retract(model,shifted,unit,target)
        if offsets is None:
            continue
        l,_ = model.normalization(offsets)
        gap = model.gap(offsets)
        choices.append((float(np.sqrt(gap*(2*l-gap))),step,l,gap,offsets))
    if not choices:
        raise ValueError("No constrained offset was found near the fixed parent")
    eff,step,l,gap,selected = min(choices,key=lambda c:c[:4])
    evals,vectors = model.spectrum(selected)
    order = np.argsort(evals)
    exact = vectors[:,order].T

    def encode(rows):
        current = rows.copy()
        angle = np.zeros((len(rows),len(edges)))
        for i,(p,c) in reversed(list(enumerate(edges))):
            theta = np.arctan2(current[:,c],current[:,p])
            angle[:,i] = theta/np.pi
            current[:,p] = np.hypot(current[:,c],current[:,p])
            current[:,c] = 0
        if not np.allclose(current[:,0],1):
            raise ValueError("Givens factorization did not reduce to the root")
        return angle

    angles = encode(exact)
    for precision in (10,11,12,13,14,16):
        theta = np.rint(angles*(1<<(precision-1))).astype(np.int64)%(1<<precision)
        returned = tools.reconstruct_u_vectors(theta/(1<<(precision-1)),edges)
        error = tools.h1_thc_reconstruction_error(
            returned,model.h1,inputs.S,inputs.beta_1,inputs.ref["electrons"],
            selected.reshape(model.shape),model.x)
        if error < 0.019:
            break
    else:
        raise ValueError("Quantized one-body rotations exceeded the error target")
    full_words = words.astype(np.int64) << (precision-brot)
    full_words[:model.n] = theta
    replacement = (selected+model.sumw).reshape(model.shape)
    record = dict(parent_lambda=initial,parent_gap=model.gap(parent),
                  fixed_X_dual_lower=float(lower),fixed_X_primal_upper=float(upper),
                  fixed_X_primal_dual_gap=float(upper-lower),
                  unconstrained_gap=model.gap(solution.x),
                  optimizer_iterations=int(solution.nit),converged=bool(solution.success),
                  selected_step=step,selected_gap=gap,selected_lambda=l,
                  selected_lambda_eff=eff,selected_angle_precision=precision,
                  quantized_one_body_error=float(error))
    return dict(data,H2_I=replacement,angle_words=full_words),precision,record


def fit_same_loaders(data,inputs,brot,tools,gap_floor):
    model = RestrictedDual(inputs,data["angle_words"],data["tree_edges"],brot,tools)
    parent = inputs.W.ravel()
    parent_gap = model.gap(parent)
    parent_lambda,dlambda = model.normalization(parent)
    parent_eff = float(np.sqrt(parent_gap*(2*parent_lambda-parent_gap)))
    parent_error,derror = model.one_body_error(parent)
    _,dgap,_ = model.state(parent)
    gap_unit = dgap/np.linalg.norm(dgap)
    error_unit = derror-gap_unit*(gap_unit@derror)
    error_unit /= np.linalg.norm(error_unit)
    tangent = -dlambda+gap_unit*(gap_unit@dlambda)
    common = tangent-error_unit*(error_unit@tangent)
    common /= np.linalg.norm(common)
    best = None
    trials = []
    for error_control in (0,0.02,0.1,0.4):
        direction = common-error_control*error_unit
        for step in (1e-5,0.0001,0.0005,0.002,0.01,0.04):
            candidate = retract(model,parent+step*direction,gap_unit,gap_floor+1e-8)
            if candidate is None:
                continue
            err,_ = model.one_body_error(candidate)
            l,_ = model.normalization(candidate)
            gap = model.gap(candidate)
            eff = float(np.sqrt(gap*(2*l-gap)))
            key = (eff,err,step,error_control)
            trials.append(dict(step=step,descent_toward_lower_error=error_control,
                               predicted_lambda_eff=eff,predicted_error_1=err,predicted_gap=gap))
            if err < 0.02-1e-7 and eff < parent_eff and (best is None or key < best[0]):
                best = (key,candidate)
    if best is None:
        return None,dict(parent_lambda_eff=parent_eff,parent_error_1=parent_error,
                         accepted=False,trials=trials)
    (eff,err,step,error_control),candidate = best
    offsets = (candidate+model.sumw).reshape(model.shape)
    info = dict(parent_lambda_eff=parent_eff,parent_error_1=parent_error,accepted=True,
                selected_lambda_eff=eff,selected_error_1=err,selected_step=step,
                selected_gap=model.gap(candidate),trials=trials)
    return dict(data,H2_I=offsets),info


def pinned_loaders(baseline,path,data):
    path.mkdir(parents=True,exist_ok=True)
    for file in baseline.glob("angle_k_*.kmb"):
        shutil.copyfile(file,path/file.name)
    np.savez_compressed(path/"submission.npz",**data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("method",choices=("dual","dual-same-loaders","mixed"))
    parser.add_argument("official_verifiers",type=Path)
    parser.add_argument("baseline",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    sys.path.insert(0,str(args.official_verifiers))
    from dfthcsos import verify
    from dfthcsos.scoreinfra import circuits,dfthc_math

    data = load_npz(args.baseline/"submission.npz")
    base_circuits = circuits.read_circuit_family(args.baseline)
    base_layout = circuits.register_layout(base_circuits)
    inputs = verify.load_inputs(args.baseline/"submission.npz")
    parent_SHA = circuits.submission_sha256(base_circuits,args.baseline/"submission.npz",data["tree_edges"])
    if args.method=="dual-same-loaders":
        candidate,record = fit_same_loaders(data,inputs,base_layout.brot,dfthc_math,verify.E_GAP_FLOOR)
        args.output.mkdir(parents=True,exist_ok=True)
        if candidate is not None:
            pinned_loaders(args.baseline,args.output,candidate)
        record.update(mode=args.method,parent_submission_sha256=parent_SHA)
        (args.output/"build.json").write_text(json.dumps(record,indent=2)+"\n",encoding="utf-8")
        print(json.dumps({k:v for k,v in record.items() if k!="trials"}),flush=True)
        return
    if args.method=="dual":
        candidate,brot,record = fit_dual(data,inputs,base_layout.brot,dfthc_math,verify.E_GAP_FLOOR)
        batch_size = min(8, (128-23)//brot)
    else:
        candidate,record = mixed_channels(data)
        brot = base_layout.brot
        batch_size = min(10,(128-23)//brot)
        pinned_loaders(args.baseline,args.output/"same_loaders",candidate)
    print(json.dumps(record),flush=True)
    family = save_family(args.output,candidate,brot,batch_size)
    record.update(parent_submission_sha256=parent_SHA,mode=args.method,
                  banks=family,brot=brot,batch_size=batch_size)
    (args.output/"build.json").write_text(json.dumps(record,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(dict(banks=len(family),brot=brot,width=max(r["qubits"] for r in family),
                          total_static_paid=sum(r["toffoli_like"] for r in family))),flush=True)


if __name__ == "__main__":
    main()
