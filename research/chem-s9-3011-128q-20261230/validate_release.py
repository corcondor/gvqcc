"""Check fixed KMBs, shapes, bytes, and the conserved contraction in the published ZIP."""
import hashlib
import io
import json
from pathlib import Path
import sys
import zipfile
import numpy as np

def measure(data):
    w = data['W']
    a = data['H2_I'] - w.sum(axis=1)
    return w @ a[:, :, None], float(np.sum(a*a) / 2)

def digest(buf):
    return hashlib.sha256(buf).hexdigest()

def validate(filename, parent, prefix, unpack=None):
    ref = json.loads(Path(prefix + '_exact.json').read_bytes())
    files = [f'angle_k_{k}.kmb' for k in range(15)] + ['submission.npz']
    with zipfile.ZipFile(filename) as z:
        assert sorted(z.namelist()) == sorted(files)
        for k, name in enumerate(files[:-1]):
            body = z.read(name)
            assert body == (parent / name).read_bytes()
            assert digest(body) == ref['banks'][k]['sha256']
        buf = z.read(files[-1])
        assert digest(buf) == ref['npz_sha256']
        with np.load(io.BytesIO(buf),allow_pickle=False) as new, np.load(parent/files[-1], allow_pickle=False) as old:
            assert set(old.files) == set(new.files)
            changed = sorted(k for k in new.files if not np.array_equal(new[k], old[k]))
            assert changed == ['H2_I', 'W']
            assert new['W'].shape == (9,127,46) and new['H2_I'].shape == (9,46)
            assert digest(new['angle_words'].astype('uint8').tobytes()) == ref['table_sha256']
            x, e = measure(old)
            y, f = measure(new)
            v = float(np.abs(x-y).max())
            assert v < 5e-11 and abs(e-f-.136127) < 5e-11
        if unpack:
            unpack.mkdir(exist_ok=False)
            for name in files:
                (unpack/name).write_bytes(z.read(name))
    return dict(zip_sha256=digest(filename.read_bytes()), submission_sha256=ref['submission_sha256'],
                identical_kmb=15, table_sha256=ref['table_sha256'], changed=changed,
                max_contraction_change=v, offset_energy_reduction=e-f)

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Do not use -O')
    print(json.dumps(validate(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3],
                              Path(sys.argv[4]) if len(sys.argv)>4 else None), indent=2))
