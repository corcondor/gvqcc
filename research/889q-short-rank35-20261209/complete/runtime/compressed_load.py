"""Load the canonical native Circuit using lossless compressed immutable backing."""
import ctypes,sys,runpy,os
from pathlib import Path
import kickmix as km
if os.environ.get('GVQ_COMPACT_BITS') == '1':
    from compact_bits import install
    install()
library=ctypes.CDLL(None)
for name in ('end_native_read','native_raw_bytes'):
    getattr(library,name).restype=ctypes.c_uint64
read=km.Circuit.from_file
def load(*args,**kwargs):
    library.begin_native_read()
    try:return read(*args,**kwargs)
    finally:
        size=library.end_native_read()
        print('compressed native KMB',size,'of',library.native_raw_bytes(),flush=True,file=sys.stderr)
km.Circuit.from_file=staticmethod(load)
sys.argv=sys.argv[1:]
sys.path.insert(0,str(Path(sys.argv[0]).resolve().parent))
runpy.run_path(sys.argv[0],run_name='__main__')
