#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Pinned q36c transplant, compare unchanged official costs, never submit.
Original builder Syed Asad Ali; maoxin123; Elias T.-H. Shieh and team; Mizero Lucky Gall.
"""
import argparse,hashlib,json,math,os,shutil,subprocess,sys,tempfile,zipfile
from pathlib import Path
ZIP_SHA='4e52c443cce48cecc1bed6555948f5da28be315fb3ad8713a7f92fc1412019b1'
INV='c04bf1d09ff7e51bede10680cdeef79e87781dfa5c179fa2bea34f28a4cafa87'
DQI='3fb3bafb43fe78f55c2d3f8b8ca996dd20738f177992cef3fca227b481ffcc0f'
DONOR='6faafb19122cb444d5b7b8699ae5505ee175c9e8b6904cb558794b90b25fa2f4'
NAMES=['invsqrt.kmb','dqi.kmb','dfthcsos/submission.npz']+[f'dfthcsos/angle_k_{i}.kmb' for i in range(15)]
PINS={
'dqi/verify_submission_dqi.py':'f14274bc0943fb9769ddb01131be6063191a15009fe1caf1d4bdd9fd25194e65',
'invsqrt/verify_submission_invsqrt.py':'ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a',
'dfthcsos/verify.py':'0775be7a528922367caebe9e4d051d6199811f1aefeaa4b793eaaa4621b8ec9d',
'dfthcsos/scoreinfra/circuits.py':'fc027b52fdcebe14404f403a089122485d097ed65d03e6d989623d620b1ab68c',
'dfthcsos/scoreinfra/costs_prepare.py':'7f1e190c42fc5325f3e6689fbbef51f95b0cb12f1c828cda92b6c088e72206da',
'dfthcsos/scoreinfra/dfthc_math.py':'ae82898d47a7a86b96378fb906e0f8a9f46003065cf19c7c09952a123b5b5af8',
'dfthcsos/scoreinfra/reference.py':'a2d5a63191d655729e29f0fde1e85fe4630bf896a91a63bb894d8d7daf71ed39'}
TASKS={'invsqrt':('invsqrt/verify_submission_invsqrt.py','invsqrt.kmb',200540928),'dqi':('dqi/verify_submission_dqi.py','dqi.kmb',102400),'dfthcsos':('dfthcsos/verify.py','dfthcsos',78016)}
def need(ok,msg):
    if not ok: raise RuntimeError(msg)
def sha(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def manifest(root):
    return {n:sha(root/n) for n in NAMES}
def unpack(base,root,pin=ZIP_SHA):
    need(sha(base)==pin,'Wrong q36c archive')
    with zipfile.ZipFile(base) as z:
        need(len(z.namelist())==18 and set(z.namelist())==set(NAMES),'Wrong layout')
        for n in NAMES:
            p=root/n;p.parent.mkdir(parents=True,exist_ok=True)
            with z.open(n) as a,p.open('wb') as b:shutil.copyfileobj(a,b,1<<22)
    return manifest(root)
def splice(src,dst,donor,before):
    for n in NAMES:
        p=dst/n;p.parent.mkdir(parents=True,exist_ok=True)
        # copy, not hardlink, to protect the original even if an external verifier writes
        shutil.copyfile(donor if n=='invsqrt.kmb' else src/n,p)
    after=manifest(dst)
    need(all(after[n]==before[n] for n in NAMES if n!='invsqrt.kmb'),'Non-target member changed')
    need(after['invsqrt.kmb']==sha(donor),'Donor mismatch')
    return after
def export(src,pins,out):
    need(not out.exists(),'Refuse overwrite')
    part=out.with_suffix('.zip.part')
    try:
        with zipfile.ZipFile(part,'x',zipfile.ZIP_DEFLATED,compresslevel=3) as z:
            for n in NAMES:z.write(src/n,n)
        with zipfile.ZipFile(part) as z:
            need(len(z.namelist())==18 and set(z.namelist())==set(NAMES),'Export layout')
            for n in NAMES:
                with z.open(n) as f:need(hashlib.file_digest(f,'sha256').hexdigest()==pins[n],'Export identity '+n)
        part.rename(out)
    finally:
        if part.exists():part.unlink()
def verify(task,root,ver,env,salt,label,out,workers,pins):
    script,target,shots=TASKS[task]
    cmd=[sys.executable,str(ver/script),str(root/target),'--salt',salt]
    if task=='invsqrt':cmd+=['--shots-per-x','64','--max-workers',str(workers)]
    elif task=='dqi':cmd+=['--num-shots','102400','--max-workers',str(workers)]
    else:cmd+=['--shots-per-address','64']
    print('START',label,flush=True)
    with (out/(label+'.stdout')).open('w') as a,(out/(label+'.stderr')).open('w') as b:
        p=subprocess.run(cmd,cwd=ver,env=env,stdout=a,stderr=b)
    need(p.returncode==0,label+' failed')
    r=json.loads((out/(label+'.stdout')).read_text())
    need(r.get('status')=='PASS' and r.get('verified_shots')==shots,label+' status/shots')
    need(math.isfinite(float(r['score'])) and float(r['score'])>0,label+' cost')
    if task=='invsqrt':
        need(r['circuit_sha256']==pins['invsqrt.kmb'] and r['num_qubits']==36 and r['worst_error_over_tolerance']<=1,label+' identity/error')
    elif task=='dqi':
        need(r['circuit_sha256']==pins['dqi.kmb'] and r['num_qubits']==900,label+' identity')
    else:
        need(r['num_circuits']==15 and r['resources']['angles_toffoli_per_pass']==3262.0,label+' chemistry mismatch')
    return r
def run(base,donor,ver,out,runtime=None,workers=4):
    base,donor,ver,out=map(lambda p:Path(p).resolve(),(base,donor,ver,out))
    out.mkdir(parents=True,exist_ok=True)
    need(sha(donor)==DONOR,'Wrong integrated donor')
    need({n:sha(ver/n) for n in PINS}==PINS,'Verifier source mismatch')
    env=dict(os.environ)
    env['PYTHONPATH']=os.pathsep.join([x for x in ([str(Path(runtime).resolve())] if runtime else [])+[str(ver.parent/'kickmix'),str(ver),env.get('PYTHONPATH','')] if x])
    native=subprocess.run([sys.executable,'-c','import kickmix as k,hashlib,json; p=k.__file__; print(json.dumps({"file":p,"sha256":hashlib.sha256(open(p,"rb").read()).hexdigest(),"version":str(getattr(k,"__version__","unknown"))}))'],env=env,cwd=ver,capture_output=True,text=True,check=True)
    native=json.loads(native.stdout.strip().splitlines()[-1])
    with tempfile.TemporaryDirectory(dir=out) as temp:
        src=Path(temp)/'base';dst=Path(temp)/'candidate';src.mkdir();dst.mkdir()
        a=unpack(base,src)
        need(a['invsqrt.kmb']==INV and a['dqi.kmb']==DQI and a['dfthcsos/submission.npz'].startswith('c8fd4ae86372fc94'),'Wrong base members')
        b=splice(src,dst,donor,a)
        export(dst,b,out/'research_candidate.zip')
        reports={};zero=True;wins=True
        for salt in ('','notebook-verification'):
            k=salt or 'default';rr={}
            for task in ('dqi','dfthcsos'):
                rr[task]=verify(task,src,ver,env,salt,task+'_'+k,out,workers,a)
            rr['base']=verify('invsqrt',src,ver,env,salt,'base_invsqrt_'+k,out,workers,a)
            rr['candidate']=verify('invsqrt',dst,ver,env,salt,'candidate_invsqrt_'+k,out,workers,b)
            zero &= rr['dqi']['value_errors']==rr['dqi']['phase_errors']==0
            wins &= float(rr['candidate']['score'])<float(rr['base']['score'])
            rr['relative_composite_factor']=(float(rr['base']['score'])/float(rr['candidate']['score']))**(1/3)
            reports[k]=rr
        need(manifest(src)==a and manifest(dst)==b and sha(base)==ZIP_SHA,'Input mutated')
        accepted=bool(zero and wins)
        if accepted:export(dst,b,out/'submission.zip')
        receipt={'accepted':accepted,'all_dqi_errors_zero':bool(zero),'both_salts_lower_cost':bool(wins),'unchanged_members':17,'base_members':a,'candidate_members':b,'reports':reports,'native_runtime':native,'owner_reported_score':33.47371,'conditional_score_proxy':33.47371*reports['default']['relative_composite_factor'],'submitted':False}
        (out/'comparison_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
        print(json.dumps({'accepted':accepted,'conditional_score_proxy':receipt['conditional_score_proxy']}))
def selftest():
    # synthetic ZIP round trip only; not official verification.
    with tempfile.TemporaryDirectory() as t:
        r=Path(t);src=r/'src';src.mkdir();dst=r/'dst';dst.mkdir();un=r/'un';un.mkdir()
        for n in NAMES:
            p=src/n;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(n.encode())
        a=manifest(src);donor=r/'donor.kmb';donor.write_bytes(b'different donor')
        z=r/'source.zip';export(src,a,z);need(unpack(z,un,sha(z))==a,'round trip')
        b=splice(un,dst,donor,a);need(b['invsqrt.kmb']!=a['invsqrt.kmb'],'not replaced')
        export(dst,b,r/'candidate.zip');need(manifest(src)==manifest(un)==a,'mutation')
        print('SYNTHETIC 17-member-preserving splice PASS')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--base',type=Path);p.add_argument('--donor',type=Path);p.add_argument('--verifiers',type=Path);p.add_argument('--output',type=Path);p.add_argument('--runtime',type=Path);p.add_argument('--workers',type=int,default=4);p.add_argument('--selftest',action='store_true')
    a=p.parse_args()
    if a.selftest:selftest()
    else:run(a.base,a.donor,a.verifiers,a.output,a.runtime,a.workers)
