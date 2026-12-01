#!/usr/bin/env python3
"""Unit boundary XOR exchange on exact #515 converter, fixed unit-gap only.
Run in #515 reproduction working tree with complete #510 dependencies.
Apache-2.0 inherited; preserve NOTICE. See the bundled native replay scripts.
"""
import json,sys,random
from pathlib import Path
import virtual_square as vs,schedule_cache as sc,integrate_parity as ip
import packed_shared as ps
ROOT=Path.cwd();OUT=Path('/mnt/data/pr517');PARENT=Path('/mnt/data/pr513')
rf,sk,mc,sp=ip.rf,ip.sk,ip.mc,ip.sp
def certify(ops):
    assert [(i,o) for i,o in enumerate(ops) if 70 in sc.foot(o)[1]]==[(969,('one',70)),(970,('ix',34,70)),(1024,('frob',70,1)),(1089,('frob',70,-1)),(1125,('sx',34,70)),(1126,('one',70))]
    assert all(34 not in sc.foot(o)[1] for o in ops[970:1126])
    assert not any(70 in sc.foot(o)[0] for o in ops[:969]+ops[1127:])
    for a in range(1,4096):
        t=1^ps.inv(a)^1
        assert t==ps.inv(a) and ps.m(a,t)==1
        assert ps.m(t,t)==ps.m(ps.inv(a),ps.inv(a))
        assert ps.E[(ps.L[t]*2*2048)%4095]==t
        assert t^ps.inv(a)^1==1
    return {'scalar_nonzero_cases':4095,'unit_boundaries':[970,1125],'scalar_write_set_intersection':[]}
def main():
    OUT.mkdir(parents=True,exist_ok=True)
    ops0=vs.conversion();order=json.loads(Path('cache_schedule.json').read_text())['order'];ops=[ops0[j] for j in order]
    proof=certify(ops);(OUT/'certificate.json').write_text(json.dumps(proof,indent=2))
    ip.build.one_direct=ip.fi.direct;ip.build.best=ip.fi.weighted_best
    src=ip.cc.install();sk.inverse_cache=ip.jr.retained
    mc.conversion=lambda m=17:ops if m==17 else vs.conversion(m)
    old_receipts=json.loads((PARENT/'stage_receipt.json').read_text());stages=[];stage_receipts=[]
    key="a,z=args;start(a);t=sk.Tape();sk.scale(t,list(words[z]),list(words[a]),cache,temp,divide=(op=='ix')^rev);seam.emit(w,t)"
    replace="""a,z=args;start(a)
            if z==70:
                assert a==34
                seam.xor(w,cache,words[z]);w.x(words[z][0])
            else:
                t=sk.Tape();sk.scale(t,list(words[z]),list(words[a]),cache,temp,divide=(op=='ix')^rev);seam.emit(w,t)"""
    assert src.count(key)==1
    ns=dict(ip.cc.ct.__dict__,emit_conv_live=ip.cc.emit_conv_live,frob_work=ip.cc.frob_work,COUNTS=ip.cc.COUNTS);exec(src.replace(key,replace),ns);new_lower=ns['lower_live']
    for b in (False,True):
        ref=Path(f'scheduled_None_{int(b)}.kmb').read_bytes();rr=old_receipts[int(b)]['new'];assert sp.digest(ref)==rr['sha256']
        mc.ct.lower=new_lower;new,nr=rf.gen(None,b,str(OUT/'unit'))
        assert nr['paid']==rr['paid']-84 and nr['cache_counts']==rr['cache_counts'];stages.append((ref,new));stage_receipts.append({'parent':rr,'candidate':nr,'delta':84});print('STAGE',b,nr,flush=True)
    (OUT/'stage_receipt.json').write_text(json.dumps(stage_receipts,indent=2))
    result=[]
    for p in json.loads((PARENT/'receipt.json').read_text()):
        raw=(PARENT/p['file']).read_bytes();assert sp.digest(raw)==p['sha256'];a=ip.stats(raw);positions=[]
        for old,new in stages:raw,pos=ip.replace(raw,old,new,True);positions.append(pos)
        b=ip.stats(raw);assert b['width']==a['width']==894 and b['bits']==a['bits'] and b['conditional_paid']==a['conditional_paid'] and a['static_paid']-b['static_paid']==168
        fn=f'UnitChart_Profile{p["profile"]}_894Q.kmb';(OUT/fn).write_bytes(raw)
        r=dict(profile=p['profile'],file=fn,source_sha256=p['sha256'],sha256=sp.digest(raw),old=a,new=b,checked_operand_streams=18,positions=positions,official=False);result.append(r);print('FULL',r,flush=True);(OUT/'receipt.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__':main()
