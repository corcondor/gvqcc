"""Apply the orthogonal rotation to the coefficient pair and keep all KMBs."""
import numpy as np,sys,shutil
from pathlib import Path
src=Path(sys.argv[1]);dst=Path(sys.argv[3]);dst.mkdir()
with np.load(src/'submission.npz',allow_pickle=False) as data:
    values=dict(data)
with np.load(sys.argv[2],allow_pickle=False) as data:
    assert set(data.files)=={'W','H2_I'}
    values.update(data)
for i in range(15):
    name=f'angle_k_{i}.kmb'
    shutil.copyfile(src/name,dst/name)
np.savez_compressed(dst/'submission.npz',**values)
