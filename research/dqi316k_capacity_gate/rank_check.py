"""Replay rank on the supplied independent simulator output; no private input or KMB is committed."""
import hashlib, pathlib, sys
p=pathlib.Path(sys.argv[1])
h=hashlib.sha256()
columns=[0]*900
for k in range(16):
    raw=(p/f'rank{k}.txt').read_bytes()
    h.update(raw)
    rows=raw.split()
    assert len(rows)==900
    for j,s in enumerate(rows):
        columns[j] |= int(s,16)<<(64*k)
assert h.hexdigest()=='818a23bb49ff2e655c5ee9501cff05a0c039e8b21d5b12ab9be9b31d526d4ea7'
piv={}
for v in [(1<<1024)-1]+columns:
    while v:
        i=v.bit_length()-1
        if i in piv: v^=piv[i]
        else:
            piv[i]=v
            break
assert len(piv)==891
assert sum(v==0 for v in columns)==10
print('augmented_rank=891; affine_rank=890; zero_columns=10')
