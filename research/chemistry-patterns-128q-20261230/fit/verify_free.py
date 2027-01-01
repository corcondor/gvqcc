"""Run both salts on the best sub-235M point from the release experiment."""
from verify_pair import audit,Path,json,sys,v
from inspect_fit import inspect
import numpy as np
if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions are required')
    directory=Path(sys.argv[1])
    parent=directory/'submission.npz'
    base=v.load_inputs(parent)
    path=Path('free235.npz')
    expected=inspect(path,dict(np.load(parent)),base,True)
    runs=audit(base,directory,path,expected)
    Path('free_pair.json').write_text(json.dumps(runs,indent=2,allow_nan=False)+'\n')
