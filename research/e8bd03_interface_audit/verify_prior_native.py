"""Re-run reviewed, self-contained donor components at their pinned sources.

These results are explicitly local components; they cannot replace a complete
900Q decoder replay. Work only in a new ignored per-PR scratch directory.
"""
import json
from pathlib import Path
import subprocess
import sys
import time
import zipfile

ROOT=Path(__file__).resolve().parent
TASKS=[
 (362,'research/dqi_gray128_cubic_mux/check_normalized.py',[]),
 (368,'research/ghost_toeplitz_width_loan/loan.py',['--native']),
 (374,'research/dqi_orbit_ternary_shadow/verify_native.py',[]),
 (375,'research/dqi_d16_exact4026/native_model.py',[]),
 (376,'research/gray128_joint_orbit_ghost/verify_sparse_chart.py',[]),
 (376,'research/gray128_joint_orbit_ghost/native_chart.py',[]),
 (377,'research/dqi_d10d11_hybrid/native_ghost36.py',['--native']),
 (378,'research/dqi_joint_subfield22/check_native_carry.py',[]),
]

def main():
    rows=[]
    for n,path,args in TASKS:
        work=ROOT/'donor_work'/f'pr{n}';work.mkdir(parents=True,exist_ok=True)
        with zipfile.ZipFile(ROOT/'evidence'/f'pr{n}'/'changed_sources.zip') as z:
            for name in z.namelist():
                if name.startswith('research/'):
                    target=work/name;target.parent.mkdir(parents=True,exist_ok=True)
                    target.write_bytes(z.read(name))
        script=work/path
        start=time.monotonic()
        result=subprocess.run([sys.executable,str(script),*args],cwd=script.parent,
            capture_output=True,text=True,encoding='utf-8',errors='replace',timeout=300)
        log=ROOT/'logs'/f'native-pr{n}-{script.stem}.log';log.parent.mkdir(exist_ok=True)
        log.write_text(result.stdout+result.stderr,encoding='utf-8')
        receipts=[]
        for file in script.parent.glob('*.json'):
            receipts.append(dict(name=file.name,content=json.loads(file.read_text())))
        row=dict(pr=n,path=path,args=args,exit_code=result.returncode,
            elapsed_seconds=time.monotonic()-start,log=str(log.relative_to(ROOT)),receipts=receipts)
        rows.append(row);print(json.dumps({k:v for k,v in row.items() if k!='receipts'}),flush=True)
        (ROOT/'donor_native_receipt.json').write_text(json.dumps(dict(scope='local donor components only',rows=rows),indent=2)+'\n')
        if result.returncode:print(result.stderr[-2000:],flush=True)

if __name__=='__main__':main()
