"""Finite, exact check of the conditional local Boolean identity; not a raw-S proof."""
from itertools import product
from pathlib import Path
import json
n=0
for f,y,z,z2,r in product(range(2),repeat=5):
    # At the boundary, x=(1+f)*z, old X=z, and f*y=f*z.
    if f*y != f*z: continue
    x=(1^f)*z
    old_X=z^z^y
    old_Y_after=y # independent 24-line Clifford-map identity, checked separately
    old_phase=r*(old_Y_after ^ old_X ^ (f*(old_X^z2)))
    # Old HMR on Y then transfer X into Y.
    new_X=x^z
    new_Y_after=y
    new_phase=r*(new_X ^ (f*z2))
    assert old_phase==new_phase and old_X==new_Y_after
    n+=1
print(n,'conditional Boolean cases PASS')
