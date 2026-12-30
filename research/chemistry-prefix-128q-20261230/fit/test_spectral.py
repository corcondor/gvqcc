"""Independent finite tests of the inequalities in SPECTRAL_ja.md."""
import unittest

import numpy as np


def clip_square(x, lo, hi):
    return np.maximum(x-lo, 0)**2 - np.maximum(x-hi, 0)**2


class SpectralCuts(unittest.TestCase):
    def test_scalar_remainders(self):
        lo, hi = -.065, .05
        centers = np.r_[np.linspace(-.32,.37,50), lo, hi]
        for y in centers:
            distance = max(0,lo-y,y-hi)
            upper = (hi-lo)/(hi-lo+2*distance)
            for rad in [.001,.01,.05,.2,.5,2.]:
                x = np.linspace(y-rad,y+rad,1001)
                gap = max(0,min(y-lo,hi-y))
                lower = 1-max(0,1-gap/rad)**2
                rem = (clip_square(x,lo,hi)-clip_square(y,lo,hi)
                       -2*np.clip(y-lo,0,hi-lo)*(x-y))
                self.assertTrue(np.all(rem >= lower*(x-y)**2-1e-13))
                self.assertTrue(np.all(rem <= upper*(x-y)**2+1e-13))

    def test_matrix_remainders(self):
        rng = np.random.default_rng(45)
        for _ in range(80):
            lo, hi = np.sort(rng.uniform(-1, 1, 2))
            A, B = rng.normal(size=(2, 8, 8))
            A, B = (A+A.T)/2, (B+B.T)/2
            vals, Q = np.linalg.eigh(A)
            slope = Q*(2*np.clip(vals-lo,0,hi-lo))@Q.T
            j = (hi-lo)/(hi-lo+2*np.maximum(0,np.maximum(lo-vals,vals-hi)))
            E = B-A
            bound = (slope*E).sum()+np.trace((Q*j@Q.T)@E@E)
            actual = (clip_square(np.linalg.eigvalsh(B),lo,hi)
                      -clip_square(vals,lo,hi)).sum()
            self.assertLessEqual(actual,bound+1e-12)


if __name__ == '__main__':
    unittest.main()
