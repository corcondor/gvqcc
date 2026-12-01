"""Retain 18 inverse dependencies across each cache lifetime. Adapted from
base/parent/retained_inverse.py. Original Apache-2.0 NOTICE retained.
Use this file in the root of GVQCC_GF64_Coset_Frobenius_894Q_FULL_RESEARCH.zip.
"""
import json,collections,sys
from pathlib import Path
import full_integrate as fi
import build, magnitude_convert as mc, splice
sk=build.sk; ORIG=sk.inverse_cache; COUNTS=collections.Counter()
def retained(t,s,r,work,erase=False,retain=False):
    assert len(s)==len(r)==12 and len(work)==18 and len(set(s+r+work))==42
    n6,n3,i3,i6=work[:6],work[6:9],work[9:12],work[12:18]
    blocks=[(n6,sk.norm_terms(s,6,sk.mul6,sk.K6,sk.T6)),(n3,sk.norm_terms(n6,3,sk.mul8,sk.K3,sk.T3)),(i3,sk.inv3_terms(n3)),(i6,sk.conjprod_terms(n6,i3,3,sk.T3))]
    t.frame(s,[sk.SUB[1<<i] for i in range(12)])
    if erase:t.frame(r,[sk.SUB[1<<i] for i in range(12)])
    else:
        for out,terms in blocks:t.block(out,terms)
    t.block(r,sk.conjprod_terms(s,i6,6,sk.T6),erase)
    if erase:
        for out,terms in reversed(blocks):t.block(out,terms,True)
    else:t.frame(r,sk.BASIS)
    t.frame(s,sk.BASIS);COUNTS['erase' if erase else 'create']+=1

def gen(v,back,tag):
    w=build.rq.Writer();COUNTS.clear();fi.counts.clear()
    if v is None:
        words=[build.W(i) for i in range(70)]+[list(range(882,894))]
        mc.ct.lower(w,mc.conversion(17),back,words,list(range(840,882)))
    else:fi.profile_pade.make(w,0,[v]+[0]*(34-v),back)
    for i in range(build.rq.ZERO,build.tl.B):w.clear(i)
    name=Path(f'{tag}_{v}_{int(back)}.kmb')
    names=[f'P{i}' for i in range(35)]+[f'N{i}' for i in range(35)] if v is None else None
    rec=build.save(w,name,'fixed-profile research',names);rec.update(cache_counts=dict(COUNTS));print(name,rec,flush=True)
    return name.read_bytes(),rec

def main():
    build.one_direct=fi.direct;build.best=fi.weighted_best
    oldc=[gen(None,b,'old') for b in (False,True)]
    sk.inverse_cache=retained;newc=[gen(None,b,'retained') for b in (False,True)]
    scan=Path('direct_44_dirty0.kmb').read_bytes();assert splice.digest(scan)=='ef0766824cfc5437f220bbfba38ff0bbcaf4d39429f1f75af3ec19403dfb830f'
    results=[]
    for br in json.loads(Path('whole_tape_new.json').read_text()):
        v=br['profile'];base=Path(br['file']).read_bytes();assert splice.digest(base)==br['sha256']
        sk.inverse_cache=ORIG;oldp=[gen(v,b,'old') for b in (False,True)]
        sk.inverse_cache=retained;newp=[gen(v,b,'retained') for b in (False,True)]
        before=[oldp[0][0],oldc[0][0],scan,oldc[1][0],oldp[1][0]];after=[newp[0][0],newc[0][0],scan,newc[1][0],newp[1][0]]
        raw,rec=fi.serialize(base,after,before)
        rec.update(profile=v,scope=br['scope'],file=f'Retained_{br["file"]}',old_prefix=[x[1] for x in oldp],new_prefix=[x[1] for x in newp],old_converter=[x[1] for x in oldc],new_converter=[x[1] for x in newc]);assert rec['width']==894 and rec['paid']<rec['old_paid']
        Path(rec['file']).write_bytes(raw);results.append(rec);print('RESULT',v,{k:rec[k] for k in ('paid','old_paid','ops','width','sha256')},flush=True);Path('retained_receipt.json').write_text(json.dumps(results,indent=2))
if __name__=='__main__':main()
