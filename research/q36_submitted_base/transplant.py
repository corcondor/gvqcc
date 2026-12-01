#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Fuse #466, #462/#469 and #476 on the submitted q36a/q36c InvSqrt component.
Original builder Syed Asad Ali; maoxin123; Elias T.-H. Shieh and team; Mizero Lucky Gall.
Research diagnostic: no score gain. Never change DQI or Chemistry here.
"""
import sys,base64,lzma,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'mizero_joint_phase_functional_rank'))
from reproduce import fuse,reconstruct,DONOR_B64,read,write,sha,test
SOURCE='c04bf1d09ff7e51bede10680cdeef79e87781dfa5c179fa2bea34f28a4cafa87'
PRUNED='1dea9641abd86406957e345a9d5dfe98355262d5c3425989d2fd56409ccb8a29'
OUT='6faafb19122cb444d5b7b8699ae5505ee175c9e8b6904cb558794b90b25fa2f4'
def combined(raw):
    assert sha(raw)==SOURCE
    h,regs,rows=read(fuse(raw));assert all(x[2]!=2124 for x in rows)
    out=[];depth=0;drop=[]
    for i,row in enumerate(rows):
        op,q,bit,cond,ang=row
        if depth:drop.append(i);depth+=(op==129)-(op==1);continue
        if cond==2124:drop.append(i);depth=int(op==129);continue
        out.append(row)
    assert depth==0 and drop==[11289,11299,11300,11301,21272]
    assert sha(write(h,regs,out))==PRUNED
    assert out[35273]==(80,(28,),1626,None,None)
    assert out[35284]==(80,(33,),1627,None,None)
    assert out[35295:35298]==[(17,(32,),None,None,None),(33,(20,32),None,None,None),(33,(21,32),None,None,None)]
    A,B,C=28,33,32;m,n,r=1626,1627,2122
    def g(op,q=(),guard=None,bit=None):
        return (op|(128 if guard is not None else 0),tuple(q),bit,guard,None)
    tail=[g(80,(A,),bit=m),g(49,(16,17,C),m),g(33,(B,C),m),g(16,(B,),m),
          g(32,(B,16),m),g(32,(B,17),m),g(32,(B,C),m),g(80,(B,),m,r),g(1,(),m),
          g(16,(C,),r),g(0,(),r),g(16,(20,),r),g(16,(21,),r),g(32,(16,17),r),g(1),
          g(34,(B,C),m),g(17,(C,),m),g(33,(20,C),m),g(33,(21,C),m),g(80,(B,),bit=n),
          g(17,(18,)),g(17,(19,)),g(48,(18,19,C),n),g(17,(19,)),g(17,(18,)),g(1,(),m),
          g(16,(C,),n),g(32,(16,17),n),g(1),g(17,(C,)),g(33,(20,C)),g(33,(21,C))]
    rows=out[:35273]+tail+out[35298:];d=write(h,regs,rows)
    assert sha(d)==OUT and len(rows)==35308
    assert sum(x[0]&127 in (48,49,50) for x in rows)==1751
    assert sum(x[0]&127==49 for x in rows)==1690
    return d
if __name__=='__main__':
    raw=reconstruct(lzma.decompress(base64.b64decode(DONOR_B64,validate=True)))
    d=combined(raw);Path('combined_diagnostic.kmb').write_bytes(d)
    print(json.dumps(dict(source=sha(raw),candidate=sha(d),panels=test(raw,d,3133452),official=False,adopt=False),indent=2))
