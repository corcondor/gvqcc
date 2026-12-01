"""Run from original #508 reproduction directory with this script and
cancel_continuant.py placed on PYTHONPATH. Exact parent archive required."""
import json,zipfile,sys
from pathlib import Path
import integrate_parity as ip, cancel_continuant as ca
rf,up,sk,cc,build,fi,mc,sp=ip.rf,ip.up,ip.sk,ip.cc,ip.build,ip.fi,ip.mc,ip.sp
archive=Path(sys.argv[1]); OUT=Path(sys.argv[2]);OUT.mkdir(exist_ok=True,parents=True)
expected=['3566a147cf1f99abf347feeb48960ce248608140f72a34387389e048f1516460','bad089f967137af6e3128da94c48c9d7da3c389674b947be1e2aceeba79756b9']
build.one_direct=fi.direct;build.best=fi.weighted_best;cc.install();sk.inverse_cache=ip.jr.retained
stages=[]; stage_receipts=[]
for b in (False,True):
    mc.conversion=up.conversion
    old,r=rf.gen(None,b,'parent508');assert r['sha256']==expected[int(b)],r
    mc.conversion=ca.conversion
    new,n=rf.gen(None,b,'cancelled');assert n['width']==r['width'] and n['paid']<r['paid']
    stages.append((old,new));stage_receipts.append(dict(old=r,new=n,delta=r['paid']-n['paid']));print('GAIN',b,r['paid'],n['paid'],flush=True)
(OUT/'stage_receipts.json').write_text(json.dumps(stage_receipts,indent=2))
with zipfile.ZipFile(archive) as z:
    parents=json.loads(z.read('exact505_receipt.json'));res=[]
    for p in parents:
        v=p['profile'];raw=z.read(p['file']);assert sp.digest(raw)==p['sha256'];base=raw;at=[]
        for o,n in stages:raw,pos=ip.replace(raw,o,n,True);at.append(pos)
        a,b=ip.stats(base),ip.stats(raw);assert b['width']==894 and a['bits']==b['bits'] and a['conditional_paid']==b['conditional_paid']
        assert a['static_paid']-b['static_paid']==sum(s['delta'] for s in stage_receipts)
        fn=OUT/f'CancelledContinuant_Profile{v}_894Q.kmb';fn.write_bytes(raw)
        row=dict(profile=v,file=fn.name,parent_sha256=p['sha256'],sha256=sp.digest(raw),old=a,new=b,unconditional_paid_saved=a['static_paid']-b['static_paid'],checked_operand_streams=18,positions=at,official=False);res.append(row);print('FUSED',row,flush=True);(OUT/'receipt.json').write_text(json.dumps(res,indent=2))
