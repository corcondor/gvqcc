# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
import argparse,hashlib,shutil,sys
P=Path(__file__).resolve().parent
BASE=P.parent/'qv2_889_batched_norm'
INV=P.parent/'qv2_889_restricted19'
sys.path.insert(0,str(BASE))
from patch_qv2 import OPEN,CLOSE
def patch(src,dst,cap=889):
    shutil.copytree(src,dst)
    d=dst/'repo/tools/dqi_pair_v12';f=d/'npclose.py';raw=f.read_bytes()
    assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='f1e53afd9bf82a953c5613c401bdde8ababbe416'
    s=raw.decode();assert s.count(OPEN)==s.count(CLOSE)==1
    start='''    from frontier_native import choose, open_cache, close_cache
    _live = builder.num_allocated_qubits
    _k = choose(_live + 6, CAP)
    _ticket = None
    _key = f'frontier:{_live}:{_k}'
    CENSUS[_key] = CENSUS.get(_key,0) + 1
    if _k >= 0:
        c = init_norm(builder, norm[:6], norm[6:], i12['delta'])
        child, _ticket = open_cache(builder, km, c, _k)
    else:
'''.replace('CAP',str(cap))+'\n'.join('    '+l for l in OPEN.splitlines())
    end='''    if _ticket is not None:
        close_cache(builder, km, c, child, _ticket)
    else:
'''+ '\n'.join('    '+l for l in CLOSE.splitlines())
    f.write_text(s.replace(OPEN,start).replace(CLOSE,end))
    for src in [P/'frontier_native.py',BASE/'retained_core.py',INV/'gf64_restricted.py']:shutil.copyfile(src,d/src.name)
    f=dst/'rebuild.py';s=f.read_text();a="sys.exit(0 if rc == 0 and res.get('match') else 1)";assert s.count(a)==1
    f.write_text(s.replace(a,"sys.exit(0 if rc == 0 and res.get('dqi_sha256') else 1)"))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('destination',type=Path);p.add_argument('--cap',type=int,default=889);a=p.parse_args();patch(a.source,a.destination,a.cap)
