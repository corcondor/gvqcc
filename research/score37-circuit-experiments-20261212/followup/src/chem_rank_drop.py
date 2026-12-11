"""Screen a one-column reduction using the exact submitted seven-bit ANGLE words."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import shutil
import sys

import numpy as np
from scipy.optimize import linear_sum_assignment


def select_options(x, offsets):
    """Include existing columns and weakest physical singular directions."""
    r, c, n, _ = x.shape
    options, kinds = [], []
    for block in range(r):
        x_rows = x[block].reshape(c, n*n)
        eig, vec = np.linalg.eigh(x_rows @ x_rows.T)
        vectors = np.c_[np.eye(c), vec[:, :4]]
        for index, v in enumerate(vectors.T):
            options.append((v @ x_rows, offsets[block] @ v, v))
            kinds.append(dict(rho=block, column=index if index < c else None,
                              singular_index=None if index < c else index-c,
                              removed_x_frobenius_squared=float(v @ (x_rows @ x_rows.T) @ v)))
    return options, kinds, c+4


def choose(r, per_block, response, kernel, attempts=56):
    """Coordinate search on the exact Frobenius residual of the Gram downdate."""
    rng = np.random.default_rng(20261212)
    slices = np.arange(r*per_block).reshape(r, per_block)
    candidates = {}
    for run in range(attempts):
        current = slices[:, -4].copy() if run == 0 else np.array([rng.choice(rows) for rows in slices])
        for _ in range(16):
            previous = current.copy()
            for rho in rng.permutation(r):
                other = np.delete(current, rho)
                rows = slices[rho]
                costs = response[rows] + 2 * kernel[rows[:, None], other].sum(axis=1)
                current[rho] = rows[np.argmin(costs)]
            if np.array_equal(previous, current):
                break
        score = response[current].sum() + np.triu(kernel[np.ix_(current,current)],1).sum()*2
        candidates[tuple(current)] = float(score)
    return sorted(candidates.items(), key=lambda item: item[1])


def assemble(weights, offsets, options, indices):
    new_weights, new_offsets = [], []
    r, b, c = weights.shape
    for rho, i in enumerate(indices):
        v = options[i][2]
        best = None
        for pivot in range(c):
            direction = v.copy()
            direction[pivot] += 1 if v[pivot] >= 0 else -1
            direction /= np.linalg.norm(direction)
            w = np.delete(weights[rho] - 2 * np.outer(weights[rho] @ direction, direction), pivot, axis=-1)
            o = np.delete(offsets[rho] - 2 * (offsets[rho] @ direction) * direction, pivot, axis=-1)
            lam = np.square(np.abs(w).sum(axis=0) + np.abs(o + w.sum(axis=0))).sum()
            if best is None or lam < best[0]:
                best = lam, w, o
        _, w, o = best
        new_weights.append(w)
        new_offsets.append(o)
    return np.array(new_weights), np.array(new_offsets)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("parent", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("verifiers", type=Path)
    args = parser.parse_args()
    sys.path.insert(0, str(args.verifiers))
    from dfthcsos import verify as judge
    from dfthcsos.scoreinfra import dfthc_math as math

    factor = args.parent / "submission.npz"
    with np.load(factor, allow_pickle=False) as src:
        data = {k: src[k] for k in src.files}
    inputs = judge.load_inputs(factor)
    n = inputs.num_orbitals
    r, _, c = inputs.w.shape
    a = math.reconstruct_u_vectors(data["angle_words"] / 64.0, data["tree_edges"])
    a /= np.linalg.norm(a, axis=1, keepdims=True)
    x = math.reconstruct_x(a[n:].reshape(*inputs.w.shape[:2], n), inputs.w)
    x = np.tril(x) + np.swapaxes(np.tril(x, k=-1), -1, -2)
    h1 = math.build_h1_prime(inputs.ref["h1_thc"], inputs.S, inputs.beta_1,
                               inputs.ref["electrons"], inputs.W, x)
    h2_delta = math.reconstruct_h2(x)
    h2_delta -= inputs.ref["tei"]
    diagonal = np.arange(n)
    h2_delta[:, :, diagonal, diagonal] -= 0.5 * inputs.S[:, :, None]
    h2_delta[diagonal, diagonal, :, :] -= 0.5 * inputs.S[None, :, :]
    gram_error = float(np.linalg.norm(h2_delta.ravel()))
    opts, kinds, per_block = select_options(x, inputs.W)
    loss = np.array([option[0] for option in opts])
    gram = np.square(loss @ loss.T)
    delta = np.diag(gram) - 2*np.sum((loss @ h2_delta.reshape(n*n,n*n))*loss,axis=1)
    candidates = choose(r, per_block, delta, gram)
    args.candidate.mkdir(parents=True, exist_ok=True)
    w, offsets = assemble(inputs.w, inputs.W, opts, candidates[0][0])
    np.savez_compressed(args.candidate/"rank44-seed.npz", w=w, offsets=offsets)
    results = []
    for indices, error_delta in candidates:
        choices = [kinds[i] for i in indices]
        error_2 = np.sqrt(max(0,gram_error**2 + error_delta))
        current = h1 + sum(opts[i][1] * opts[i][0].reshape(n,n) for i in indices)
        eigenvalues, eigenvectors = np.linalg.eigh(current)
        rows, targets = linear_sum_assignment(-np.abs(a[:n] @ eigenvectors))
        reconstructed = (a[rows].T * eigenvalues[targets]) @ a[rows]
        error_1 = np.linalg.norm(reconstructed-current)
        results.append(dict(error_1=float(error_1), error_2=float(error_2), removed=choices))
        if error_1 > judge.ERROR_1_THRESHOLD or error_2 > judge.ERROR_2_THRESHOLD:
            continue
        w, offsets = assemble(inputs.w, inputs.W, opts, indices)
        data["W"] = w
        data["H2_I"] = offsets+w.sum(axis=1)
        for path in args.parent.glob("angle_k_*.kmb"):
            shutil.copy2(path,args.candidate/path.name)
        np.savez_compressed(args.candidate/"submission.npz", **data)
        break
    record = dict(parent_sha256=sha256(factor.read_bytes()).hexdigest(), from_rank=c, to_rank=c-1,
                  initial_error_2=gram_error, combinations=len(candidates), results=results)
    (args.candidate / "rank-drop.json").write_text(json.dumps(record, indent=2)+"\n")
    print(json.dumps({**record, "results":results[:1]}),flush=True)


if __name__ == "__main__":
    main()
