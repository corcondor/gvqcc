"""Replay original changed Lean sources without silently repairing donors."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import zipfile

ROOT=Path(__file__).resolve().parent
ALLOWED={'propext','Classical.choice','Quot.sound'}

def main():
    p=argparse.ArgumentParser();p.add_argument('--lean',required=True)
    p.add_argument('--only-pr',type=int,nargs='+');a=p.parse_args()
    lean=Path(a.lean).resolve()
    version=subprocess.run([str(lean),'--version'],capture_output=True,text=True,check=True).stdout.strip()
    assert '4.35.0' in version,version
    previous=json.loads((ROOT/'lean_receipt.json').read_text()) if a.only_pr and (ROOT/'lean_receipt.json').exists() else None
    rows=[r for r in previous['rows'] if r['pr'] not in a.only_pr] if previous else []
    for archive in sorted((ROOT/'evidence').glob('pr*/changed_sources.zip')):
        n=int(archive.parent.name[2:])
        if a.only_pr and n not in a.only_pr:continue
        with zipfile.ZipFile(archive) as z:
            for name in z.namelist():
                if not name.endswith('.lean'): continue
                raw=z.read(name)
                target=ROOT/'lean_sources'/f'pr{n}'/name
                target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(raw)
                out=subprocess.run([str(lean),'-j1','-DwarningAsError=true',str(target)],capture_output=True,text=True,encoding='utf-8',errors='replace',timeout=180)
                log=out.stdout+out.stderr
                logpath=ROOT/'logs'/f'lean-pr{n}-{target.stem}.log'
                logpath.parent.mkdir(exist_ok=True);logpath.write_text(log,encoding='utf-8')
                checks=re.findall(r'depends on axioms: \[([^\]]*)\]',log)
                banned=[s for s in checks if not {x.strip() for x in s.split(',') if x.strip()} <= ALLOWED]
                expected=len(re.findall(r'^\s*#print\s+axioms\b',raw.decode(),re.M))
                observed=len(checks)+log.count('does not depend on any axioms')
                rows.append(dict(pr=n,path=name,source_sha256=hashlib.sha256(raw).hexdigest(),exit_code=out.returncode,
                    expected_axiom_prints=expected,observed_axiom_prints=observed,banned_axiom_rows=banned,
                    strict_success=out.returncode==0 and expected==observed and not banned,
                    missing_local_mathlib="unknown module prefix 'Mathlib'" in log,
                    log=str(logpath.relative_to(ROOT))))
                print(json.dumps(rows[-1]),flush=True)
    # The user's pinned commit contains a separate three-lemma development.
    baseline=ROOT.parents[1]/'research/dqi_v110_phase_witness_repair/late_flag_sparse24/GuardTransport.lean'
    out=subprocess.run([str(lean),'-j1','-DwarningAsError=true',str(baseline)],capture_output=True,text=True,encoding='utf-8',errors='replace',timeout=180)
    (ROOT/'logs'/'lean-baseline.log').write_text(out.stdout+out.stderr,encoding='utf-8')
    result=dict(lean_version=version,mode='original changed files; warnings as errors; printed axiom whitelist',
        baseline_exit_code=out.returncode,rows=sorted(rows,key=lambda r:r['pr']),failures=[r for r in rows if not r['strict_success']],
        limitation='Axiom-print coverage is audited as written; this does not formalize full KMB semantics or unprinted declarations.')
    (ROOT/'lean_receipt.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')

if __name__=='__main__':main()
