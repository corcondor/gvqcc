#!/usr/bin/env python3
"""Run only with private Kaggle input data. No automatic submission.
Original builder Syed Asad Ali; maoxin123, Elias T.-H. Shieh/team, Mizero.
Inherit upstream Apache-2.0 NOTICE and LICENSE.
"""
from pathlib import Path
import os,sys,hashlib,zipfile,json,subprocess,shutil,tempfile,math
BASE='4e52c443cce48cecc1bed6555948f5da28be315fb3ad8713a7f92fc1412019b1'
INV='c04bf1d09ff7e51bede10680cdeef79e87781dfa5c179fa2bea34f28a4cafa87'
DQI='3fb3bafb43fe78f55c2d3f8b8ca996dd20738f177992cef3fca227b481ffcc0f'
DONORS={'integrated478':'6faafb19122cb444d5b7b8699ae5505ee175c9e8b6904cb558794b90b25fa2f4','hmr488':'4400707e65260205c82a7cdc66df32ce21bdbcf8e223c92d8b28c33726b3f98e'}
NAMES=['invsqrt.kmb','dqi.kmb','dfthcsos/submission.npz']+[f'dfthcsos/angle_k_{i}.kmb' for i in range(15)]
PINS={'dqi/verify_submission_dqi.py':'f14274bc0943fb9769ddb01131be6063191a15009fe1caf1d4bdd9fd25194e65','invsqrt/verify_submission_invsqrt.py':'ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a','dfthcsos/verify.py':'0775be7a528922367caebe9e4d051d6199811f1aefeaa4b793eaaa4621b8ec9d','dfthcsos/scoreinfra/circuits.py':'fc027b52fdcebe14404f403a089122485d097ed65d03e6d989623d620b1ab68c','dfthcsos/scoreinfra/costs_prepare.py':'7f1e190c42fc5325f3e6689fbbef51f95b0cb12f1c828cda92b6c088e72206da','dfthcsos/scoreinfra/dfthc_math.py':'ae82898d47a7a86b96378fb906e0f8a9f46003065cf19c7c09952a123b5b5af8','dfthcsos/scoreinfra/reference.py':'a2d5a63191d655729e29f0fde1e85fe4630bf896a91a63bb894d8d7daf71ed39'}
TASKS={'invsqrt':('invsqrt/verify_submission_invsqrt.py',200540928),'dqi':('dqi/verify_submission_dqi.py',102400),'dfthcsos':('dfthcsos/verify.py',78016)}
REF={'invsqrt':2076774.233715282,'dqi':24439463583672.93,'dfthcsos':3355599588.3155375}
I=Path('/kaggle/input');O=Path('/kaggle/working');O.mkdir(exist_ok=True)
def need(v,m):
    if not v:raise RuntimeError(m)
def sha(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def save(name,v):
    p=O/name;t=p.with_suffix('.tmp');t.write_text(json.dumps(v,indent=2)+'\n');t.replace(p)
def parse(s):
    a=[]
    for i,c in enumerate(s):
        if c!='{':continue
        try:
            v,_=json.JSONDecoder().raw_decode(s[i:])
            if isinstance(v,dict) and {'status','score','verified_shots'}<=v.keys():a.append(v)
        except ValueError:pass
    need(a,'No official JSON result');return a[-1]
def manifest(p):
    with zipfile.ZipFile(p) as z:
        names=[r.filename for r in z.infolist() if not r.is_dir()]
        need(len(names)==18 and set(names)==set(NAMES),'Wrong member layout')
        d={}
        for n in NAMES:
            with z.open(n) as f:d[n]=hashlib.file_digest(f,'sha256').hexdigest()
        return d
def main():
    bases=[p for p in I.rglob('package_q36c.bin') if sha(p)==BASE]
    need(len(bases)==1,'Exact submitted archive unavailable')
    src=bases[0];ds=src.parent
    r=json.loads((ds/'source_receipt.json').read_text());need(r['submission_ref']==59196416 and r['public_score']=='33.47371' and r['archive_sha256']==BASE,'Unverified submission mapping')
    before=manifest(src);need(before['invsqrt.kmb']==INV and before['dqi.kmb']==DQI and before['dfthcsos/submission.npz'].startswith('c8fd4ae86372fc94'),'Original member mismatch')
    need(all(sha(ds/(n+'.kmb'))==h for n,h in DONORS.items()),'Donor identity mismatch')
    roots=[p.parent.parent for p in I.rglob('verify_submission_invsqrt.py')]
    ver=next((p for p in roots if all((p/k).is_file() and sha(p/k)==h for k,h in PINS.items())),None)
    need(ver is not None,'Pinned official verifier files unavailable')
    rt=O/'runtime';rt.mkdir(exist_ok=True)
    for p in (ver.parent/'kickmix').rglob('kickmix*.so'):shutil.copyfile(p,rt/p.name)
    env=dict(os.environ,PYTHONPATH=os.pathsep.join([str(rt),str(ver.parent/'kickmix'),str(ver)]))
    q=subprocess.run([sys.executable,'-c','import kickmix as k; print(k.__file__)'],env=env,cwd=ver,capture_output=True,text=True,check=True)
    native=Path(q.stdout.strip().splitlines()[-1]).resolve()
    need(native.is_relative_to(rt.resolve()) or native.is_relative_to((ver.parent/'kickmix').resolve()),'Wrong native runtime')
    for f in ('NOTICE.txt','LICENSE.txt'):shutil.copyfile(ds/f,O/f)
    results={'submitted':False,'base_archive_sha256':BASE,'submission_ref':59196416,'members':before,'runtime_sha256':sha(native),'reports':{},'complete':False}
    save('comparison_receipt.json',results)
    def verify(task,p,salt,label):
        rel,shots=TASKS[task];cmd=[sys.executable,str(ver/rel),str(p)]
        if salt:cmd+=['--salt',salt]
        if task!='dfthcsos':cmd+=['--max-workers','4']
        ident=sha(p) if p.is_file() else None
        print('START',label,flush=True)
        with (O/(label+'.stdout')).open('w') as a,(O/(label+'.stderr')).open('w') as b:run=subprocess.run(cmd,cwd=ver,env=env,stdout=a,stderr=b)
        need(run.returncode==0,label+' verifier failed')
        r=parse((O/(label+'.stdout')).read_text())
        need(r['status']=='PASS' and r['verified_shots']==shots,label+' status/shot count')
        need(math.isfinite(float(r['score'])) and float(r['score'])>0,label+' invalid cost')
        if ident is not None:need(sha(p)==ident,label+' input mutated')
        if task=='invsqrt':need(r.get('num_qubits')==36 and r.get('worst_error_over_tolerance',math.inf)<=1,label+' width/phase')
        if task=='dqi':need(r.get('num_qubits')==900 and 'value_errors' in r and 'phase_errors' in r,label+' DQI result')
        if task=='dfthcsos':
            need(r.get('resources',{}).get('angles_toffoli_per_pass')==3262 or r.get('toffoli_count')==13024,label+' chemistry resources')
        # Some original verifier versions do not report the circuit hash;
        # always check the actual bytes before and after, and verify any emitted hash.
        if r.get('circuit_sha256') is not None:need(r['circuit_sha256']==ident,label+' reported hash mismatch')
        print('PASS',label,r['score'],r['verified_shots'],flush=True);return r
    with tempfile.TemporaryDirectory() as td:
        root=Path(td)
        with zipfile.ZipFile(src) as z:
            for n in NAMES:
                p=root/n;p.parent.mkdir(parents=True,exist_ok=True)
                with z.open(n) as a,p.open('wb') as b:shutil.copyfileobj(a,b,1<<22)
        need({n:sha(root/n) for n in NAMES}==before,'Extraction mismatch')
        variants={'base':root/'invsqrt.kmb',**{n:ds/(n+'.kmb') for n in DONORS}}
        for salt in ('','notebook-verification'):
            k=salt or 'default'
            shared={t:verify(t,p,salt,t+'_'+k) for t,p in [('dqi',root/'dqi.kmb'),('dfthcsos',root/'dfthcsos')]}
            rr={'shared':shared,'variants':{}};results['reports'][k]=rr;save('comparison_receipt.json',results)
            for name,fp in variants.items():
                inv=verify('invsqrt',fp,salt,name+'_'+k)
                score=math.exp(sum(math.log(REF[t]/float(v['score'])) for t,v in dict(shared,invsqrt=inv).items())/3)
                rr['variants'][name]={'invsqrt':inv,'combined_score':score};save('comparison_receipt.json',results)
            need({n:sha(root/n) for n in NAMES}==before,'Original files changed')
        zero=all(r['shared']['dqi']['value_errors']==r['shared']['dqi']['phase_errors']==0 for r in results['reports'].values())
        accepted=[n for n in DONORS if zero and all(r['variants'][n]['combined_score']>max(33.47371,r['variants']['base']['combined_score']) for r in results['reports'].values())]
        for name in DONORS:
            p=O/('diagnostic_'+name+'.zip')
            need(not p.exists(),'Existing output')
            with zipfile.ZipFile(p,'x',zipfile.ZIP_DEFLATED,compresslevel=3) as z:
                for n in NAMES:z.write(variants[name] if n=='invsqrt.kmb' else root/n,n)
            d=dict(before,**{'invsqrt.kmb':DONORS[name]});need(manifest(p)==d,'Roundtrip identity mismatch')
            if name in accepted and not (O/'submission.zip').exists():shutil.copyfile(p,O/'submission.zip')
        results.update(complete=True,all_dqi_errors_zero=zero,accepted_for_review=accepted,unchanged_members=17)
        need(sha(src)==BASE,'Source mutated')
        save('comparison_receipt.json',results)
if __name__=='__main__':main()
