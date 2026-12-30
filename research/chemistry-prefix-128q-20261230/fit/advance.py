"""Continue from the 20-step checkpoint with the accepted regularization schedule."""
from solve import attempt, evalall, f0, load, np, save, scale

schedule = [.00032, .00032, .003, .00085, .00085, .00032, .00085, .00032, .00085]


def advance():
    x = load('iter20.npz')
    best = (f0-evalall(x)[0])*scale
    for j, reg in enumerate(schedule):
        start = best
        tol = 1.00002 if j == 0 else np.inf
        for r, gain in attempt(x, reg=reg, first=80, correct=95, rounds=2,
                               shift=.00055, ridge=.00008, open_tol=tol):
            if gain > best:
                x, best = r, gain
        if best <= start:
            raise ArithmeticError('Could not reproduce accepted step')
        print('accepted', j+21, reg, tol, best, flush=True)
    save(x, 'advanced')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    advance()
