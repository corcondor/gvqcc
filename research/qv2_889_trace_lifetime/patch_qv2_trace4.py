from pathlib import Path
import argparse,sys,shutil
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'parent'))
from patch_qv2_frontier import patch as old_patch
def patch(src,dst,cap=889):
    old_patch(src,dst,cap)
    d=dst/'repo/tools/dqi_pair_v12'
    f=d/'npclose.py';s=f.read_text()
    anchor='    from frontier_native import choose, open_cache, close_cache'
    assert s.count(anchor)==1
    f.write_text(s.replace(anchor,'    from frontier_native import choose, open_cache\n    from native_trace4 import close_cache'))
    for name in ('phase.py','phase4.py','native_trace4.py'):shutil.copyfile(HERE/name,d/name)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('destination',type=Path);p.add_argument('--cap',type=int,default=889);a=p.parse_args();patch(a.source,a.destination,a.cap)
