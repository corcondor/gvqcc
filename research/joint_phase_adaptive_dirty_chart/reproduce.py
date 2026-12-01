#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Whole physical KMB rewrite. Selected #466 exact research reference.
Cost neutral diagnostic only. Upstream original builder Syed Asad Ali,
maoxin123, Elias T.-H. Shieh/team, Mizero. Inherited NOTICE/LICENSE retained."""
import base64,lzma,json,sys,argparse
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
sys.path[:0]=[str(ROOT/'r3262_maoxin36'),str(ROOT/'mizero_joint_phase_functional_rank')]
from build_deferred import read,write,reconstruct,sha
from merge import DONOR_B64
from reproduce import fuse,test
SOURCE='4c97f7f7121b736490ac4e1b33ccdb175e55665e7d0b9f65fe033aec07f9b7bd'
TARGET='580129b355f41617fe6ed0c42367df8c15367742600970ac66748ce0f56776f8'
def rewrite(raw):
    assert sha(raw)==SOURCE
    h,regs,rows=read(raw);assert write(h,regs,rows)==raw
    assert rows[35278]==(80,(28,),1626,None,None)
    assert rows[35289]==(80,(33,),1627,None,None)
    A,B,C=28,33,32;m,n,r=1626,1627,2122
    def gate(op,q=(),guard=None,bit=None):return (op|(128 if guard is not None else 0),tuple(q),bit,guard,None)
    out=[gate(80,(A,),bit=m)]
    out.extend([gate(49,(16,17,C),m),gate(33,(B,C),m),gate(16,(B,),m),gate(32,(B,16),m),gate(32,(B,17),m),gate(32,(B,C),m)])
    out.extend([gate(80,(B,),m,r),gate(1,(),m),gate(16,(C,),r),gate(0,(),r),gate(16,(20,),r),gate(16,(21,),r),gate(32,(16,17),r),gate(1)])
    out.extend([gate(34,(B,C),m),gate(17,(C,),m),gate(33,(20,C),m),gate(33,(21,C),m),gate(80,(B,),bit=n)])
    out.extend([gate(17,(18,)),gate(17,(19,)),gate(48,(18,19,C),n),gate(17,(19,)),gate(17,(18,))])
    out.extend([gate(1,(),m),gate(16,(C,),n),gate(32,(16,17),n),gate(1),gate(17,(C,)),gate(33,(20,C)),gate(33,(21,C))])
    rr=rows[:35278]+out+rows[35303:];d=write(h,regs,rr)
    assert sha(d)==TARGET and len(rr)==35313 and read(d)[0][2]==36
    assert [r[4] for r in rows if r[4] is not None]==[r[4] for r in rr if r[4] is not None]
    assert sum(r[0]&127 in (48,49,50) for r in rr)==1753
    assert sum(r[0]&127==49 for r in rr)==1691
    assert sum(r[0]&127==80 for r in rr)==1597
    return d
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--limit',type=int,default=3133452);a=p.parse_args()
    raw=fuse(reconstruct(lzma.decompress(base64.b64decode(DONOR_B64,validate=True))))
    d=rewrite(raw);Path('adaptive_dirty36.kmb').write_bytes(d)
    rows=test(raw,d,a.limit)
    report=dict(source=sha(raw),target=sha(d),reports=rows,official=False,adopted=False)
    Path('adaptive_dirty36_receipt.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
