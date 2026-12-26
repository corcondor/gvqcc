"""Extract the pinned reference table from the unchanged angle_words array."""
import sys,hashlib
from pathlib import Path
import numpy as np
with np.load(Path(sys.argv[1])/'submission.npz',allow_pickle=False)as z:
    t=z['angle_words']
    assert t.shape==(1219,75)
    table=t.astype('uint8').tobytes()
if hashlib.sha256(table).hexdigest()!='1f83fa82a8ce8c6d2725a28519caffac54e36e4e21d105085c090fad282768c6':
    raise ValueError('unexpected table')
path=Path(__file__).resolve().with_name('reference.u8')
if path.exists():
    if path.read_bytes()!=table:raise ValueError('conflicting reference')
else:path.write_bytes(table)
