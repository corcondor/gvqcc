"""Cross-check the recomputed quantities against archived binary64 observations."""
from pathlib import Path
import numpy as np
import json
import sys

def read(f): return json.loads(Path(f).read_text())
here=Path(sys.argv[1])
if not __debug__:raise RuntimeError('Enable assertions')
for name in ['bounds.json','strong.json','edge.json','momentum.json']:
    actual=read(name)
    stored=read(here/name)
    assert actual.keys()==stored.keys()
    for k,row in actual.items():
        assert row['compression_top']<0
        sq=row['base']+row['lower_triangle_sq']+row['tail_sq']
        np.testing.assert_allclose(sq,row['lower']**2,rtol=1.e-12,atol=1.e-15)
        np.testing.assert_allclose(row['lower'],stored[k]['lower'],rtol=0,atol=1.e-8)
        print(name,k,row['lower'])
trials=read('trials.json')['trials']
for k,row in read(here/'trials.json')['trials'].items():
    np.testing.assert_allclose(row['error_2'],trials[k]['error_2'],rtol=0,atol=1.e-8)
assert read('strong.json')['38']['lower']>.02
assert read('strong.json')['44']['lower']<.02<trials['44']['error_2']
assert read('momentum.json')['40']['lower']>.02
assert read('momentum.json')['44']['lower']<.02<trials['44']['error_2']
