"""Projected trust-region corrections after a coupled Gram solve."""
from coupled import *

def solve(pre, initial=30, rounds=3, steps=70, damping=.01):
    y = cgfit(pre, initial)
    free0 = free.copy()
    for epoch in range(rounds):
        y, idx, restricted = fix(y, pre)
        free.ravel()[idx] = False
        b = snap(y)
        free[:] = free0
        dy = y.reshape(x0.shape)
        d = b[:, :127] - w
        e = d - dy[:, :127]
        u = d @ d.transpose(0, 2, 1) + e @ w.transpose(0, 2, 1) + w @ e.transpose(0, 2, 1)
        grad = np.zeros(x0.shape)
        grad[:, :127] = F.mu[1] * (JJ @ e + (blocks @ u[None] @ KK).sum(1) @ w)
        r = -g - F.lin(y) - F.p(grad).ravel()
        d = restricted(r)
        t = r @ d
        print('round', epoch + 1, 'residual', norm(r), 'norm', norm(y), 'fixed', len(idx), flush=True)
        for _ in range(steps):
            u = F.lin(d) + damping * d
            if d @ u <= 0:
                raise ArithmeticError('negative curvature before trust step')
            length = t / (d @ u)
            y += length * d
            r -= length * u
            z = restricted(r)
            s = r @ z
            d = z + d * (s / t)
            t = s
        if idx:
            y[idx] = -x0.ravel()[idx]
        z, extra, _ = fix(y, pre)
        free.ravel()[idx + extra] = False
        b, gain, ok = quality(snap(z))
        free[:] = free0
        print('round', epoch + 1, 'gain', gain, 'changes of sign', (b*x0<0).sum(), 'ok', ok, flush=True)
    if not ok or gain<=0:
        raise ArithmeticError('no usable candidate')
    save(b, 'result')

if __name__ == '__main__':
    solve(coupled(.002, .0004))
