#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Original Syed Asad Ali; maoxin123; Elias T.-H. Shieh/team; Mizero.
# Preserve inherited NOTICE/LICENSE. Reject invalid circuits; never submit.
import importlib.util, json, sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
spec=importlib.util.spec_from_file_location('hmr488',ROOT/'q36_hmr_exact_guard/reproduce.py')
M=importlib.util.module_from_spec(spec);spec.loader.exec_module(M)
C=M.cross
official=C.reconstruct(C.lzma.decompress(C.base64.b64decode(C.DONOR_B64,validate=True)))
base=C.fuse(official);integrated,_=C.merge(base,C.pr469.prune(base),'469')
raw,_=M.emit(integrated)
assert M.sha(raw)=='4400707e65260205c82a7cdc66df32ce21bdbcf8e223c92d8b28c33726b3f98e'
h,regs,rows=M.read(raw)
i=35228
assert rows[i]==(80,(24,),1619,None,None)
assert all(r[2]!=1619 for r in rows[:i])
xs=np.tile(np.array([1,2,3,4,5,15,16,17],dtype=np.uint32),8192)
u=C.run(rows,xs,144,h[3]) if hasattr(C,'run') else None
# The inherited #466 replay module provides the bit-parallel run.
import reproduce as source
if u is None:u=source.run(rows,xs,144,h[3])
out=[]
for cond,expected,bad in [(2105,'d9f54eb4ff6e00e31d3759952a74e6bbcb8b18ce1cef455a64903350b15dab97',12096),(2111,'b954b314087b90531d35e53f4c96012b57c3e9baf4f48b32d172b29dd5074ec0',12268)]:
 b=h[3];hh=h[:];hh[3]+=1
 rr=rows[:i]+[(65,(),b,None,None),(194,(),b,cond,None),(208,(24,),1619,b,None)]+rows[i+1:]
 new=M.write(hh,regs,rr);assert M.sha(new)==expected,M.sha(new)
 v=source.run(rr,xs,144,hh[3])
 rot=0
 for (ang,a),(ang2,b0) in zip(u[2],v[2],strict=True):
  assert ang==ang2
  rot|=a^b0
 report=dict(cond=cond,sha256=expected,shots=len(xs),base_restore=u[0].bit_count(),new_restore=v[0].bit_count(),phase=(u[1]^v[1]).bit_count(),rotation=rot.bit_count(),base_paid=u[3]/len(xs),candidate_paid=v[3]/len(xs),accepted=False)
 assert report['base_restore']==report['phase']==report['rotation']==0 and report['new_restore']==bad,report
 out.append(report)
print(json.dumps(out,indent=2))
