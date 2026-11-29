"""Native full-circuit receipt for an exact measurement scheduling change."""
from pathlib import Path
from full_check import replay
import json
if __name__=='__main__':
    p=Path('adopted.kmb');c=Path('adopted_transport.kmb');panels=Path('pr372/toe/panels')
    seed=202611290729
    a=replay(p,2048,256,seed);b=replay(c,2048,256,seed)
    print('finished ordinary',file=__import__('sys').stderr,flush=True)
    x=replay(p,2048,256,seed,panels);y=replay(c,2048,256,seed,panels)
    assert a['out_hash']==b['out_hash'] and a['paid']==b['paid']
    assert x['out_hash']==y['out_hash'] and x['panels']==y['panels']
    print(json.dumps(dict(scope='full emitted adopted Gray128 transport and original, native equality; not a repair',
          ordinary=dict(parent=a,child=b),archive=dict(parent=x,child=y)),indent=2))
