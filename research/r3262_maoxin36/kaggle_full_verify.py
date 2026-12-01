#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Exact r3262 + c04bf1d0, all three unmodified official verifiers.
No submission. Fail closed on hash, sampling, error or score mismatch.
"""
from pathlib import Path
import argparse, base64, hashlib, json, lzma, math, os, subprocess, sys, tempfile, zipfile
import merge
from build_deferred import reconstruct

HERE=Path(__file__).resolve().parent
PIN=json.loads((HERE/'r3262_exact_pins.json').read_text())
PINS=PIN['pins']
TARGET='c04bf1d09ff7e51bede10680cdeef79e87781dfa5c179fa2bea34f28a4cafa87'
CHEM_ID=PIN['chemistry_submission_sha256']
VERIFIER_PINS={
 'dqi/verify_submission_dqi.py':'f14274bc0943fb9769ddb01131be6063191a15009fe1caf1d4bdd9fd25194e65',
 'invsqrt/verify_submission_invsqrt.py':'ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a',
 'dfthcsos/verify.py':'0775be7a528922367caebe9e4d051d6199811f1aefeaa4b793eaaa4621b8ec9d',
 'dfthcsos/scoreinfra/circuits.py':'fc027b52fdcebe14404f403a089122485d097ed65d03e6d989623d620b1ab68c',
 'dfthcsos/scoreinfra/costs_prepare.py':'7f1e190c42fc5325f3e6689fbbef51f95b0cb12f1c828cda92b6c088e72206da',
 'dfthcsos/scoreinfra/dfthc_math.py':'ae82898d47a7a86b96378fb906e0f8a9f46003065cf19c7c09952a123b5b5af8',
 'dfthcsos/scoreinfra/reference.py':'a2d5a63191d655729e29f0fde1e85fe4630bf896a91a63bb894d8d7daf71ed39',
}
SCRIPTS={'invsqrt':'invsqrt/verify_submission_invsqrt.py','dqi':'dqi/verify_submission_dqi.py','dfthcsos':'dfthcsos/verify.py'}
SHOTS={'invsqrt':200540928,'dqi':102400,'dfthcsos':78016}
SALTS=('', 'notebook-verification')
def require(ok,message):
    if not ok: raise RuntimeError(message)
def sha(path):
    with Path(path).open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
def hash_members(root,pins):
    actual={n:sha(root/n) for n in sorted(pins)}
    require(actual==pins,'Wrong members: '+str([n for n in pins if pins[n]!=actual[n]]))
    return actual
def dump(path,obj):
    path.write_text(json.dumps(obj,indent=2)+'\n')
def verify_report(task,r,pins):
    require(r['status']=='PASS' and r['verified_shots']==SHOTS[task],task+' failed or wrong shot count')
    require(math.isfinite(float(r['score'])) and float(r['score'])>0,task+' invalid cost')
    if task=='invsqrt':
        require(r['circuit_sha256']==TARGET and r['num_qubits']==36 and r['num_ops']==35471,'wrong invsqrt')
        require(r['worst_error_over_tolerance']<=1 and r['score']<PIN['baseline_costs']['invsqrt'],'invsqrt tolerance/cost')
    elif task=='dqi':
        require(r['circuit_sha256']==pins['dqi.kmb'] and r['num_qubits']==900 and r['num_ops']==158899695,'wrong DQI')
        require(r['value_errors']==r['phase_errors']==0,'DQI errors')
    else:
        require(r['submission_sha256']==CHEM_ID and r['num_circuits']==15,'wrong chemistry')
        require(r['resources']['angles_toffoli_per_pass']==3262.0,'wrong chemistry paid')
def run_full(base,ver,output,runtime=None,workers=4):
    base,ver,output=map(lambda p:Path(p).resolve(),(base,ver,output))
    output.mkdir(parents=True,exist_ok=True)
    final=output/'r3262_mizero36_OFFICIAL_PASS.zip'
    require(not final.exists(),'Refusing overwrite of existing final ZIP')
    donor=reconstruct(lzma.decompress(base64.b64decode(merge.DONOR_B64,validate=True)))
    require(len(PINS)==18 and hashlib.sha256(donor).hexdigest()==TARGET,'wrong pins/donor')
    before=hash_members(base,PINS)
    verified={n:sha(ver/n) for n in VERIFIER_PINS}
    require(verified==VERIFIER_PINS,'Official verifier source SHA mismatch')
    env=dict(os.environ)
    paths=[str(Path(runtime).resolve())] if runtime else []
    paths += [str(ver.parent/'kickmix'),str(ver),env.get('PYTHONPATH','')]
    env['PYTHONPATH']=os.pathsep.join(p for p in paths if p)
    p=subprocess.run([sys.executable,'-c','import kickmix as k,hashlib,json; p=k.__file__; print(json.dumps({"file":p,"sha256":hashlib.sha256(open(p,"rb").read()).hexdigest(),"version":str(getattr(k,"__version__","unknown"))}))'],env=env,cwd=ver,text=True,capture_output=True,check=True)
    native=json.loads(p.stdout.strip().splitlines()[-1]); print('Native runtime',native,flush=True)
    reports={}; expected=dict(PINS,**{'invsqrt.kmb':TARGET})
    with tempfile.TemporaryDirectory(prefix='r3262_mizero36_',dir=output) as d:
        stage=Path(d)
        for n in PINS:
            p=stage/n; p.parent.mkdir(parents=True,exist_ok=True)
            if n=='invsqrt.kmb': p.write_bytes(donor)
            else: p.symlink_to(base/n)
        hash_members(stage,expected)
        for task in ('invsqrt','dfthcsos','dqi'):
            target=stage/({'invsqrt':'invsqrt.kmb','dqi':'dqi.kmb','dfthcsos':'dfthcsos'}[task])
            reports[task]={}
            for salt in SALTS:
                label=salt or 'default'; tag=task+'_'+label
                cmd=[sys.executable,str(ver/SCRIPTS[task]),str(target),'--salt',salt]
                if task=='invsqrt': cmd+=['--shots-per-x','64','--max-workers',str(workers)]
                elif task=='dqi': cmd+=['--num-shots','102400','--max-workers',str(workers)]
                else: cmd+=['--shots-per-address','64']
                print('START',tag,flush=True)
                with (output/(tag+'.stdout')).open('w') as out,(output/(tag+'.stderr')).open('w') as err:
                    result=subprocess.run(cmd,cwd=ver,env=env,stdout=out,stderr=err)
                require(result.returncode==0,tag+' verifier exit '+str(result.returncode))
                report=json.loads((output/(tag+'.stdout')).read_text())
                verify_report(task,report,expected); reports[task][label]=report
                dump(output/(tag+'.json'),report); print('PASS',tag,report['score'],flush=True)
        actual=hash_members(stage,expected)
        require(hash_members(base,PINS)==before,'Base changed during verification')
        costs={t:r['default']['score'] for t,r in reports.items()}
        score=PIN['baseline_score']*math.prod(PIN['baseline_costs'][t]/costs[t] for t in costs)**(1/3)
        require(score>PIN['baseline_score'] and score>33.36,'No admitted score improvement')
        tmp=final.with_suffix('.zip.part')
        require(not tmp.exists(),'Partial output already exists')
        try:
            with zipfile.ZipFile(tmp,'w',zipfile.ZIP_DEFLATED,compresslevel=3) as z:
                for n in sorted(expected): z.write(stage/n,n)
            with zipfile.ZipFile(tmp) as z:
                require(len(z.namelist())==18 and set(z.namelist())==set(expected),'Wrong ZIP member layout')
                for n in expected:
                    with z.open(n) as f: require(hashlib.file_digest(f,'sha256').hexdigest()==expected[n],'ZIP member mismatch '+n)
            tmp.rename(final)
        finally:
            if tmp.exists(): tmp.unlink()
    receipt={'status':'ALL_TASKS_OFFICIAL_PASS','score':score,'baseline_score':PIN['baseline_score'],'delta':score-PIN['baseline_score'],'costs':costs,'reports':reports,'native_runtime':native,'verifier_pins':verified,'base_members':before,'final_members':actual,'unchanged_members':17,'zip_sha256':sha(final),'submitted':False}
    dump(output/'full_official_receipt.json',receipt)
    (output/'NOTICE.txt').write_text(merge.__doc__+'\nDeferred phase repair: Elias T.-H. Shieh and team; Mizero Lucky Gall walkthrough.\n')
    (output/'LICENSE.txt').write_bytes((HERE/'LICENSE.txt').read_bytes())
    print(json.dumps({'score':score,'delta':score-PIN['baseline_score'],'zip':str(final)},indent=2),flush=True)
    return receipt
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--base-dir',type=Path,required=True)
    p.add_argument('--competition',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--runtime',type=Path)
    p.add_argument('--workers',type=int,default=4)
    a=p.parse_args()
    run_full(a.base_dir,a.competition/'verifiers',a.output,a.runtime,a.workers)
