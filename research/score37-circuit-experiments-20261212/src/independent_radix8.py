"""Independent integer implementation for an isolated recurrence check."""

import json
from math import isqrt
import platform
from random import Random


def main():
    rng = Random(371212)
    inputs = [1,2,3,3133452]+[rng.randrange(1,3133453) for _ in range(4096)]
    for x in inputs:
        residual = 1<<72
        y, xy = 0,0
        for slot in range(36,-1,-3):
            digit = sum(residual >= (b*xy << (slot+1))+(b*b*x << (2*slot))
                        for b in range(1,8))
            residual -= (digit*xy << (slot+1))+(digit*digit*x << (2*slot))
            y += digit<<slot
            xy += digit*x<<slot
            assert residual==(1<<72)-x*y*y and xy==x*y
        assert y==isqrt((1<<72)//x)
    print(json.dumps(dict(radix8_recurrence_inputs=len(inputs),mismatches=0,
                          required_cost_product_ratio=(33.71001/37)**3,
                          python=platform.python_version())))


if __name__=="__main__":
    main()
