# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
import argparse,sys,shutil
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parent/x) for x in ('qv2_889_trace_lifetime','qv2_889_score_frontier','qv2_889_batched_norm','qv2_889_restricted19')]
from patch_qv2_trace import patch as old_patch
def patch(src,dst,cap=889):
    old_patch(src,dst,cap)
    d=dst/'repo/tools/dqi_pair_v12';f=d/'npclose.py';s=f.read_text()
    a='    from native_trace import close_cache';assert s.count(a)==1
    f.write_text(s.replace(a,'    from mixed_trace_adapter import close_cache'))
    for name in ('mixed_phase_core.py','mixed_trace_adapter.py'):shutil.copyfile(HERE/name,d/name)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('destination',type=Path);p.add_argument('--cap',type=int,default=889);a=p.parse_args();patch(a.source,a.destination,a.cap)
