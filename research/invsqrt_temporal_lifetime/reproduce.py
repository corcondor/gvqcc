# SPDX-License-Identifier: Apache-2.0
# Original builder Syed Asad Ali; preserve inherited Apache-2.0 NOTICE and LICENSE.
import sys, json, collections
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'r3262_maoxin36'))
from build_deferred import read,write,sha
PARENT='85fbda03a5b4eb56ee4bf1f918211f9b8f04538b804757d5c6c00bdc44bf6ce3'
CHILD='e2a7f95f8b8be9808b5769253736b950c43cc40607a18a6906f1069a03393839'
OLD=[(49,(32,33,19),None,None,None),
(49,(19,21,18),None,None,None),
(33,(19,18),None,None,None),
(33,(33,18),None,None,None),
(80,(19,),1714,None,None),
(160,(32,33),None,1714,None),
(33,(28,20),None,None,None),
(49,(20,34,19),None,None,None),
(33,(28,20),None,None,None),
(33,(19,18),None,None,None),
(49,(28,18,19),None,None,None),
(17,(19,),None,None,None),
(19,(19,),None,None,(329648543062384389069939577783483015618).to_bytes(16,'little')),
(17,(19,),None,None,None),
(33,(26,18),None,None,None),
(33,(34,18),None,None,None),
(49,(20,18,19),None,None,None),
(33,(34,18),None,None,None),
(33,(26,18),None,None,None),
(33,(19,18),None,None,None),
(17,(18,),None,None,None),
(19,(18,),None,None,(339617752920930528088365533567993811355).to_bytes(16,'little')),
(17,(18,),None,None,None),
(33,(19,18),None,None,None),
(80,(19,),499,None,None),
(33,(28,20),None,None,None),
(160,(20,18),None,499,None),
(33,(28,20),None,None,None),
(160,(28,34),None,499,None),
(160,(20,26),None,499,None),
(80,(18,),500,None,None),
(33,(28,20),None,None,None),
(160,(20,34),None,500,None),
(33,(28,20),None,None,None),
(49,(32,33,19),None,None,None)]
NEW=[(49,(32,33,18),None,None,None),
(49,(18,21,19),None,None,None),
(33,(18,19),None,None,None),
(33,(33,19),None,None,None),
(33,(28,20),None,None,None),
(49,(20,34,36),None,None,None),
(33,(28,20),None,None,None),
(33,(36,19),None,None,None),
(49,(28,19,36),None,None,None),
(17,(36,),None,None,None),
(19,(36,),None,None,(329648543062384389069939577783483015618).to_bytes(16,'little')),
(17,(36,),None,None,None),
(33,(26,19),None,None,None),
(33,(34,19),None,None,None),
(49,(20,19,36),None,None,None),
(33,(34,19),None,None,None),
(33,(26,19),None,None,None),
(33,(36,19),None,None,None),
(17,(19,),None,None,None),
(19,(19,),None,None,(339617752920930528088365533567993811355).to_bytes(16,'little')),
(17,(19,),None,None,None),
(33,(36,19),None,None,None),
(80,(36,),499,None,None),
(33,(28,20),None,None,None),
(160,(20,19),None,499,None),
(33,(28,20),None,None,None),
(160,(28,34),None,499,None),
(160,(20,26),None,499,None),
(80,(19,),500,None,None),
(33,(28,20),None,None,None),
(160,(20,34),None,500,None),
(33,(28,20),None,None,None),
(34,(18,19),None,None,None)]
raw=Path(sys.argv[1]).read_bytes()
assert sha(raw)==PARENT
h,reg,r=read(raw);assert h[2]==36 and len(r)==35340
assert r[10682:10717]==OLD
assert [i for i,t in enumerate(r) if t[2]==1714]==[10686]
assert [i for i,t in enumerate(r) if t[3]==1714]==[10687]
assert [t[4] for t in OLD if t[0]==19]==[t[4] for t in NEW if t[0]==19]
rr=r[:10682]+NEW+r[10717:];hh=h[:];hh[2]=37
d=write(hh,reg,rr);assert sha(d)==CHILD
assert read(d)[2]==rr
Path('lifetime_candidate.kmb').write_bytes(d)
def counts(r):
 c=collections.Counter(x[0]&127 for x in r)
 return dict(ops=len(r),CCX=c[49],CCZ=c[48],CSWAP=c[50],HMR=c[80],paid=c[49]+c[48]+c[50])
a,b=counts(r),counts(rr)
assert a['paid']-b['paid']==1 and a['HMR']-b['HMR']==1
print(json.dumps(dict(parent=PARENT,child=CHILD,width=[36,37],before=a,after=b,exact_expected_paid=[1435,1434],official=False),indent=2))
