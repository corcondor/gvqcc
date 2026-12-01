#!/usr/bin/env python3
"""Use already configured Kaggle credentials only. No public data upload,
no competition submission, no private file or credential in Actions artifacts."""
import os,sys,re,subprocess,tempfile,json,hashlib,zipfile,shutil,importlib.util,time
from pathlib import Path
from decimal import Decimal
ROOT=Path(__file__).resolve().parents[2]
HERE=Path(__file__).resolve().parent
BASE='4e52c443cce48cecc1bed6555948f5da28be315fb3ad8713a7f92fc1412019b1'
REF=59196416;SCORE=Decimal('33.47371')
DONORS={'integrated478':'6faafb19122cb444d5b7b8699ae5505ee175c9e8b6904cb558794b90b25fa2f4','hmr488':'4400707e65260205c82a7cdc66df32ce21bdbcf8e223c92d8b28c33726b3f98e'}
def need(v,msg):
    if not v:raise RuntimeError(msg)
def sha(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def save(p,v):p.write_text(json.dumps(v,indent=2)+'\n')
def cli(label,*args):
    p=subprocess.run(['kaggle',*args],capture_output=True,text=True,stdin=subprocess.DEVNULL)
    # Deliberately never print raw CLI stdout/stderr: repository is public.
    need(p.returncode==0,'Kaggle '+label+' failed (exit '+str(p.returncode)+')')
    return p.stdout
def main():
    need(bool(os.getenv('KAGGLE_API_TOKEN') or (os.getenv('KAGGLE_USERNAME') and os.getenv('KAGGLE_KEY'))),'NO_EXISTING_KAGGLE_AUTH')
    owner=os.getenv('KAGGLE_USERNAME') or 'imtceed'
    need(re.fullmatch(r'[A-Za-z0-9_-]+',owner),'Invalid configured username')
    s=cli('submission status','competitions','submission',str(REF))
    m=re.search(r'Public Score\s*:\s*(\d+(?:\.\d+)?)',s,re.I)
    need(m is not None and Decimal(m.group(1)).quantize(Decimal('0.00001'))==SCORE,'Submission score mismatch')
    print('SUBMISSION_SCORE_CONFIRMED',flush=True)
    with tempfile.TemporaryDirectory(prefix='q36c-private-') as td:
        root=Path(td);dl=root/'download';dl.mkdir();ds=root/'data';ds.mkdir();k=root/'kernel';k.mkdir()
        cli('submission download','competitions','submission-download',str(REF),'-p',str(dl))
        matches=[p for p in dl.rglob('*') if p.is_file() and sha(p)==BASE];need(len(matches)==1,'Original submission archive hash mismatch')
        shutil.copyfile(matches[0],ds/'package_q36c.bin')
        # Donors were built in the previous uncredentialed step.
        for n,h in DONORS.items():
            p=Path(os.environ['DONOR_DIR'])/(n+'.kmb');need(sha(p)==h,'Donor hash mismatch');shutil.copyfile(p,ds/p.name)
        import zipfile
        with zipfile.ZipFile(matches[0]) as z:
            names=[i.filename for i in z.infolist() if not i.is_dir()]
            expect=['invsqrt.kmb','dqi.kmb','dfthcsos/submission.npz']+[f'dfthcsos/angle_k_{i}.kmb' for i in range(15)]
            need(len(names)==18 and set(names)==set(expect),'Submission layout mismatch')
        save(ds/'source_receipt.json',dict(submission_ref=REF,public_score=str(SCORE),archive_sha256=BASE))
        print('EXACT_SUBMITTED_ARCHIVE_CONFIRMED',flush=True)
        shutil.copyfile(ROOT/'research/r3262_maoxin36/LICENSE.txt',ds/'LICENSE.txt')
        # Exact inherited attribution text, not confidential material.
        (ds/'NOTICE.txt').write_text('VQCC own-circuit portfolio\nCopyright 2026 Syed Asad Ali. Licensed under Apache-2.0.\nCredits: Syed Asad Ali, working with a team of AI agents (GPT-6 Astra Pro, Gemini 4 Argon, Fable 5.2, Mythos 5.2 and Opus 5.2), with Claude Science supporting the research.\nLineage notice: The inverse-square-root generator, DQI decoder generator (v12 and later), chemistry loader compiler, and all circuits built from them are original work of Syed Asad Ali (Kaggle syed3000). Every redistribution must include the full attribution and name Syed Asad Ali first. Later contributors: Team ThemBones (Danish Ali), Rithvik Redrouthu, varianceofx, evgendvorkin, maoxin123, Elias T.-H. Shieh and team, Mizero Lucky Gall, corcondor, Tony Li / Entangled Team, The Loose Goose, Atakan Aldemir, SomeJoint, James Day, goodpjw2008 and ozertuu. Preserve Apache-2.0 notices.\n')
        slug='gvqcc-q36-remeasure-'+os.environ['GITHUB_RUN_ID']
        dsid=owner+'/'+slug
        save(ds/'dataset-metadata.json',{'title':'GVQCC exact q36 comparison '+os.environ['GITHUB_RUN_ID'],'id':dsid,'licenses':[{'name':'apache-2.0'}],'description':'Private source archive and pinned research candidates. No public distribution.'})
        cli('private dataset create','datasets','create','-p',str(ds),'-q')
        print('PRIVATE_DATASET_CREATED',flush=True)
        for _ in range(60):
            state=cli('dataset status','datasets','status',dsid)
            if re.search(r'\bready\b',state,re.I):break
            need(not re.search(r'\b(error|failed)\b',state,re.I),'Dataset processing failed')
            time.sleep(5)
        else:raise RuntimeError('Private dataset not ready')
        shutil.copyfile(HERE/'private_compare.py',k/'verify.py')
        save(k/'kernel-metadata.json',{'id':dsid,'title':'GVQCC exact q36 official comparison '+os.environ['GITHUB_RUN_ID'],'code_file':'verify.py','language':'python','kernel_type':'script','is_private':True,'enable_gpu':False,'enable_tpu':False,'enable_internet':False,'dataset_sources':[dsid],'competition_sources':['google-verifiable-quantum-circuit-compilation'],'kernel_sources':[],'model_sources':[]})
        cli('private evaluation launch','kernels','push','-p',str(k))
        print('PRIVATE_OFFICIAL_EVALUATION_LAUNCHED',flush=True)
        # The current job reports actual launch status, not a scored result.
if __name__=='__main__':main()
