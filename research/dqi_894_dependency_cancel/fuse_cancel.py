import json
from pathlib import Path
import cancel_word as cw, integrate_parity as ip
rf,cc,sk,mc,sp=ip.rf,ip.cc,ip.sk,ip.mc,ip.sp
OUT=Path('/mnt/data/pr509');OUT.mkdir(exist_ok=True)
def main():
    ip.build.one_direct=ip.fi.direct;ip.build.best=ip.fi.weighted_best;cc.install();sk.inverse_cache=ip.jr.retained
    expected=json.loads(Path('../converter_receipt.json').read_text());stages=[];stage_rec=[]
    for b in (False,True):
        mc.conversion=cw.up.conversion;old,rr=rf.gen(None,b,'original508');assert rr['sha256']==expected[int(b)]['sha256'],rr
        mc.conversion=cw.conversion;new,nr=rf.gen(None,b,'cancel');assert rr['paid']>nr['paid'];stages.append((old,new));stage_rec.append({'parent':rr,'candidate':nr,'delta':rr['paid']-nr['paid']});print('SAVING',stage_rec[-1],flush=True)
    (OUT/'stage_receipt.json').write_text(json.dumps(stage_rec,indent=2))
    report=[]
    for r in json.loads(Path('../exact505_receipt.json').read_text()):
        v=r['profile'];raw=Path('..',r['file']).read_bytes();assert sp.digest(raw)==r['sha256'];base=raw;positions=[]
        for o,n in stages:raw,at=ip.replace(raw,o,n,True);positions.append(at)
        old,now=ip.stats(base),ip.stats(raw);assert now['width']==894 and now['bits']==old['bits'] and now['conditional_paid']==old['conditional_paid']
        assert old['static_paid']-now['static_paid']==sum(r['delta'] for r in stage_rec)
        f=OUT/f'Cancelled_Profile{v}_894Q.kmb';f.write_bytes(raw);rec=dict(profile=v,source_sha256=r['sha256'],sha256=sp.digest(raw),file=f.name,**now,old_static_paid=old['static_paid'],unconditional_paid_saved=old['static_paid']-now['static_paid'],positions=positions,checked_operand_streams=18,official=False)
        report.append(rec);(OUT/'receipt.json').write_text(json.dumps(report,indent=2));print('FUSED',rec,flush=True)
if __name__=='__main__':main()
