"""Replay self-contained components from the newly observed diagnostic branch."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import zipfile

ROOT=Path(__file__).resolve().parent
PREFIX='research/dqi_v110_phase_witness_repair/'

def main():
    p=argparse.ArgumentParser();p.add_argument('--lean');p.add_argument('--native',action='store_true');a=p.parse_args()
    source=ROOT/'evidence/parallel-v110/changed_sources.zip'
    pin=json.loads((source.parent/'summary.json').read_text(encoding='utf-8'))
    assert hashlib.sha256(source.read_bytes()).hexdigest()==pin['source_zip_sha256']
    work=ROOT/'donor_work/parallel-v110';work.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(source) as z:z.extractall(work)
    rows=[]
    tasks=[]
    if a.native:
        tasks=[('routed_toeplitz_phase/verify_grouped.py',[]),
               ('weight_stratified_guard/capture_kickmix.py',['capture_forms.json']),
               ('weight_stratified_guard/bridge.py',[])]
    for file,args in tasks:
        script=work/PREFIX/file
        r=subprocess.run([sys.executable,str(script),*args],cwd=script.parent,
                         capture_output=True,text=True,encoding='utf-8',errors='replace',timeout=180)
        log=f'logs/parallel-{script.stem}.log';(ROOT/log).write_text(r.stdout+r.stderr,encoding='utf-8')
        assert r.returncode==0,r.stdout+r.stderr
        try:result=json.loads(r.stdout)
        except json.JSONDecodeError:result=r.stdout
        rows.append(dict(path=PREFIX+file,exit_code=r.returncode,log=log,result=result))
        print(json.dumps(dict(path=file,exit_code=r.returncode)),flush=True)
    if a.lean:
        for file in sorted((work/PREFIX).rglob('*.lean')):
            raw=file.read_text(encoding='utf-8')
            expected=len(re.findall(r'^\s*#print\s+axioms\b',raw,re.M))
            r=subprocess.run([a.lean,'-j1','-DwarningAsError=true',str(file)],capture_output=True,
                             text=True,encoding='utf-8',errors='replace',timeout=180)
            text=r.stdout+r.stderr;log=f'logs/parallel-lean-{file.stem}.log'
            (ROOT/log).write_text(text,encoding='utf-8')
            axioms=re.findall(r'depends on axioms: \[([^\]]*)\]',text)
            assert r.returncode==0,text
            assert len(axioms)+text.count('does not depend on any axioms')==expected
            assert all({s.strip() for s in row.split(',') if s.strip()}<={'propext','Classical.choice','Quot.sound'} for row in axioms)
            rows.append(dict(path=str(file.relative_to(work)),exit_code=0,axiom_prints=expected,log=log))
            print(json.dumps(rows[-1]),flush=True)
    for mode,enabled in [('native',a.native),('lean',bool(a.lean))]:
        if not enabled:continue
        selected=[r for r in rows if r['path'].endswith('.lean')==(mode=='lean')]
        (ROOT/f'parallel_{mode}_receipt.json').write_text(json.dumps(dict(
            source_head='3af04472b5f3ad3791cc39f09e17670198cbbc8c',
            scope='Local components/proofs only; full native decoder trials remain peer receipts',rows=selected),indent=2)+'\n',encoding='utf-8')

if __name__=='__main__':main()
