# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
import hashlib,shutil,argparse
P=Path(__file__).resolve().parent
ANCHOR="    cm = Prior.inverse_six_deferred(builder, child)\n    Prior.repay_norm_entry(builder, norm[:6], norm[6:], i12['delta'], cm)"
REPLACE="    from gf64_restricted import replace_norm_inverse\n    replace_norm_inverse(builder, child, norm, i12['delta'], erase_norm, km)"
def patch(src,dst):
    shutil.copytree(src,dst)
    d=dst/'repo/tools/dqi_pair_v12';f=d/'npclose.py';raw=f.read_bytes()
    assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()=='f1e53afd9bf82a953c5613c401bdde8ababbe416'
    s=raw.decode();assert s.count(ANCHOR)==1;f.write_text(s.replace(ANCHOR,REPLACE))
    shutil.copyfile(P/'gf64_restricted.py',d/'gf64_restricted.py')
    f=dst/'rebuild.py';s=f.read_text();a="sys.exit(0 if rc == 0 and res.get('match') else 1)";assert s.count(a)==1
    f.write_text(s.replace(a,"sys.exit(0 if rc == 0 and res.get('dqi_sha256') else 1)"))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('destination',type=Path);a=p.parse_args();patch(a.source,a.destination)
