#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Upstream Syed Asad Ali, maoxin123, Elias T.-H. Shieh/team, Mizero Lucky Gall.
# Inherited NOTICE/LICENSE apply. Research-only, no submission.
import argparse, importlib.util, json, sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'mizero_joint_phase_functional_rank'))
from reproduce import fuse,test,read,write,reconstruct,sha,DONOR_B64,base64,lzma
spec=importlib.util.spec_from_file_location('pr469',ROOT/'mizero_branch_rank/reproduce.py')
pr469=importlib.util.module_from_spec(spec);spec.loader.exec_module(pr469)
OFFICIAL='c04bf1d09ff7e51bede10680cdeef79e87781dfa5c179fa2bea34f28a4cafa87'
PR466='4c97f7f7121b736490ac4e1b33ccdb175e55665e7d0b9f65fe033aec07f9b7bd'
PINS={
 '469':('1dea9641abd86406957e345a9d5dfe98355262d5c3425989d2fd56409ccb8a29','6faafb19122cb444d5b7b8699ae5505ee175c9e8b6904cb558794b90b25fa2f4'),
 '473':('27a98b98e1a5b0d92e8d993ed6b9cc50fac869ac7545b11e26e772fc363ed7e0','3a7b54a3ecff8b8df8b109de31f2de0d4ac55eab68f3ff28027bdb6fad461f6e'),
 '477':('b4c6a4ae23e864efc33be715f0966a3f1c4995c5591d925f0a374e27c5d5d6c7','fca3bfacfa2b1034d63fd56840b3d71e90b84a4ef440dd621473bf5a3250ee61')}
def patch():
    A,B,C=28,33,32;m,n,r=1626,1627,2122
    def gate(op,q=(),guard=None,bit=None):return (op|(128 if guard is not None else 0),tuple(q),bit,guard,None)
    out=[gate(80,(A,),bit=m)]
    out.extend([gate(49,(16,17,C),m),gate(33,(B,C),m),gate(16,(B,),m),gate(32,(B,16),m),gate(32,(B,17),m),gate(32,(B,C),m)])
    out.extend([gate(80,(B,),m,r),gate(1,(),m),gate(16,(C,),r),gate(0,(),r),gate(16,(20,),r),gate(16,(21,),r),gate(32,(16,17),r),gate(1)])
    out.extend([gate(34,(B,C),m),gate(17,(C,),m),gate(33,(20,C),m),gate(33,(21,C),m),gate(80,(B,),bit=n)])
    out.extend([gate(17,(18,)),gate(17,(19,)),gate(48,(18,19,C),n),gate(17,(19,)),gate(17,(18,))])
    out.extend([gate(1,(),m),gate(16,(C,),n),gate(32,(16,17),n),gate(1),gate(17,(C,)),gate(33,(20,C)),gate(33,(21,C))])
    return out
def merge(orig,base,variant):
    assert sha(orig)==PR466 and sha(base)==PINS[variant][0]
    _,_,source=read(orig);h,regs,rows=read(base)
    start,stop=35278,35303
    assert source[start]==(80,(28,),1626,None,None)
    hits=[i for i,o in enumerate(rows) if o[0]==80 and o[2]==1626];assert len(hits)==1
    cut=hits[0];mp={};rev={}
    assert len(rows[cut:])>=len(source[start:])
    for a,b in zip(source[start:],rows[cut:cut+len(source[start:])],strict=True):
        assert (a[0],a[2],a[3],a[4])==(b[0],b[2],b[3],b[4])
        for i,j in zip(a[1],b[1],strict=True):
            assert mp.get(i,j)==j and rev.get(j,i)==i
            mp[i]=j;rev[j]=i
    rr=rows[:cut]+[(o,tuple(mp[w] for w in q),m,g,ang) for o,q,m,g,ang in patch()]+rows[cut+stop-start:]
    d=write(h,regs,rr);assert sha(d)==PINS[variant][1],sha(d)
    assert read(d)[0][2]==36
    assert [r[4] for r in rows if r[4] is not None]==[r[4] for r in rr if r[4] is not None]
    assert sum(r[0]&127 in (48,49,50) for r in rr)==1751
    assert sum(r[0]&127==49 for r in rr)==1690
    assert sum(r[0]&127==80 for r in rr)==1597
    return d,mp
def main():
    p=argparse.ArgumentParser();p.add_argument('--variant',choices=PINS,default='469');p.add_argument('--atlas-base',type=Path);p.add_argument('--limit',type=int,default=3133452);a=p.parse_args()
    raw=reconstruct(lzma.decompress(base64.b64decode(DONOR_B64,validate=True)));assert sha(raw)==OFFICIAL
    orig=fuse(raw)
    base=pr469.prune(orig) if a.variant=='469' and a.atlas_base is None else a.atlas_base.read_bytes()
    d,mp=merge(orig,base,a.variant)
    Path('fused_'+a.variant+'_476.kmb').write_bytes(d)
    report={'official_reference':OFFICIAL,'candidate':sha(d),'map':mp,'variant':a.variant,'paired':test(raw,d,a.limit),'official':False,'adopted':False}
    print(json.dumps(report,indent=2))
if __name__=='__main__':main()
