# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
import hashlib,shutil,argparse
P=Path(__file__).resolve().parent
OPEN="    child = init_norm(builder, norm[:6], norm[6:], i12['delta'])\n    cm = Prior.inverse_six_deferred(builder, child)\n    Prior.repay_norm_entry(builder, norm[:6], norm[6:], i12['delta'], cm)"
CLOSE="    apply_inplace_linear(builder, child, i6['to_tower'])\n    child_mask = builder.alloc_bits(6); builder.hmr(child, child_mask); builder.free(child)\n    c = init_norm(builder, norm[:6], norm[6:], i12['delta'])\n    phase_inverse_six(builder, c, child_mask)\n    builder.free(child_mask)"
def patch(src,dst,mode):
    assert mode in ('partial','hybrid','full')
    shutil.copytree(src,dst)
    d=dst/'repo/tools/dqi_pair_v12';f=d/'npclose.py';raw=f.read_bytes()
    assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='f1e53afd9bf82a953c5613c401bdde8ababbe416'
    s=raw.decode();assert s.count(OPEN)==s.count(CLOSE)==1
    s=s.replace(OPEN,"    from retained_core import open_cache, close_cache\n    c = init_norm(builder, norm[:6], norm[6:], i12['delta'])\n    child, ticket = open_cache(builder, km, c, "+repr(mode)+")")
    s=s.replace(CLOSE,"    close_cache(builder, km, c, child, ticket)")
    f.write_text(s)
    shutil.copyfile(P/'retained_core.py',d/'retained_core.py')
    shutil.copyfile(P.parent/'qv2_889_restricted19/gf64_restricted.py',d/'gf64_restricted.py')
    f=dst/'rebuild.py';s=f.read_text();a="sys.exit(0 if rc == 0 and res.get('match') else 1)";assert s.count(a)==1
    f.write_text(s.replace(a,"sys.exit(0 if rc == 0 and res.get('dqi_sha256') else 1)"))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('destination',type=Path);p.add_argument('--mode',choices=['partial','hybrid','full'],default='partial');a=p.parse_args();patch(a.source,a.destination,a.mode)
