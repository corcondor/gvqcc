"""Check the independently recomputed scores and averaged compression tests."""
import json
from pathlib import Path
import sys
import numpy as np


def check(folder):
    for c,name in ((41,'tr41.json'),(44,'tr44.json'),(41,'final41.json')):
        row = json.loads(Path(name).read_text())
        ref = json.loads((folder / name).read_text())
        assert row['c'] == ref['c'] == c
        assert row['compression_top'] < 0
        caps = np.array([row['all_caps'][str(j)] for j in range(39,46)])
        ref_caps = np.array([ref['all_caps'][str(j)] for j in range(39,46)])
        assert np.all(np.diff(caps) <= 0)
        assert caps[c-39] == row['lower']
        np.testing.assert_allclose(caps, ref_caps, rtol=0, atol=1e-8)
        parts = row['parts']
        assert all(sorted(x['order']) == list(range(9)) and x['weight'] > 0 for x in parts)
        assert sum(x['weight'] for x in parts) == 1
        score = sum(x['weight'] * (x['base'] + x['below'] + x['tail_sq']) for x in parts)
        np.testing.assert_allclose(score, row['lower']**2, rtol=1e-12)
        np.testing.assert_allclose(row['lower'], ref['lower'], rtol=0, atol=1e-8)
        print(c, row['lower'], row['compression_top'])
        if name == 'final41.json':
            assert row['lower'] > .020
    name = 'ceiling44.json'
    row = json.loads(Path(name).read_text())
    ref = json.loads((folder / name).read_text())
    assert row['c'] == 44 and row['min_eigenvalue'] > 0
    assert sorted(row['order']) == list(range(9))
    assert row['ceiling'] < .020
    np.testing.assert_allclose(row['residual_sq'] + row['penalty'], row['ceiling']**2, rtol=1e-12)
    np.testing.assert_allclose(row['ceiling'], ref['ceiling'], atol=1e-8, rtol=0)
    new = json.loads(Path('restarts.json').read_text())
    for k, r in json.loads((folder / 'restarts.json').read_text()).items():
        assert r['steps'] == new[k]['steps']
        np.testing.assert_allclose(new[k]['best'], r['best'], rtol=0, atol=1e-8)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    check(Path(sys.argv[1]))
