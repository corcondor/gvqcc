from emit import *
from functools import lru_cache

@lru_cache(maxsize=None)
def get(k):
    """Cache only in this interpreter. Input circuits are decoded from parent/."""
    s = Shift(k)
    return s, Factor(s)
