#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Measurement-only full 889Q QV2 rebuild and unchanged official verification.
Requires the licensed source kit and original competition inputs; never submits.
"""
from pathlib import Path
import argparse,hashlib,json,os,subprocess,sys
from patch_qv2_mixed import patch
BASE="3c03fa53dd86be8e2ea3caa5d37597d371bc49426605a57a6ae8d31adc3c2ef3"
VERIFIER="f14274bc0943fb9769ddb01131be6063191a15009fe1caf1d4bdd9fd25194e65"
KICKMIX="c66b3216c4029e0cdfd09054306aa0feadf53ab2f50c1164e37f752874e5005e"
INCUMBENT_ZERO_ERROR_DQI=305022264877.43474
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def run(cmd,log,env=None):
    p=subprocess.run(cmd,env=env,capture_output=True,text=True)
    log.with_suffix(".stdout").write_text(p.stdout);log.with_suffix(".stderr").write_text(p.stderr)
    assert p.returncode==0,(cmd,p.returncode,p.stderr[-2000:])
    return p.stdout
def main():
    p=argparse.ArgumentParser();p.add_argument("kit",type=Path);p.add_argument("official",type=Path);p.add_argument("output",type=Path);p.add_argument("--python",default=sys.executable);a=p.parse_args()
    kit,off,out=(x.resolve() for x in (a.kit,a.official,a.output))
    v=off/"verifiers/dqi/verify_submission_dqi.py";km=off/"kickmix/kickmix.so"
    assert sha(v)==VERIFIER and sha(km)==KICKMIX,"exact official runtime required"
    out.mkdir(exist_ok=False,parents=True)
    patched=out/"patched_kit";patch(kit,patched,889)
    cpu=str(min(os.sched_getaffinity(0)))
    env=dict(os.environ,PYTHONPATH=os.pathsep.join((str(off/"kickmix"),str(off/"verifiers"))))
    results={}
    for tag,root in (("base",kit),("mixed4",patched)):
        dest=out/tag
        run([a.python,str(root/"rebuild.py"),"--official",str(off),"--python",a.python,"--out",str(dest),"--cpu",cpu,"--no-sandbox"],out/(tag+"_build"))
        c=dest/"build/dqi.kmb";h=sha(c)
        if tag=="base":assert h==BASE,"baseline hash mismatch"
        else:assert h!=BASE,"overlay did not change full circuit"
        results[tag]={"sha256":h,"salts":{}}
        for salt in ("","notebook-verification"):
            cmd=[a.python,str(v),str(c),"--max-workers","1"]
            if salt:cmd+=["--salt",salt]
            txt=run(cmd,out/(tag+"_"+(salt or "default")),env);r=json.loads(txt)
            assert r["circuit_sha256"]==h and r["verified_shots"]==102400
            results[tag]["salts"][salt]={k:r[k] for k in ("status","score","num_qubits","toffoli_count","value_errors","phase_errors","reaction_depth","num_ops","verified_shots")}
            (out/"measurement.json").write_text(json.dumps(results,indent=2))
    checks=[]
    for salt in ("","notebook-verification"):
        old=results["base"]["salts"][salt];new=results["mixed4"]["salts"][salt]
        checks.append(new["status"]=="PASS" and new["num_qubits"]<=889 and new["value_errors"]==new["phase_errors"]==0 and new["score"]<min(old["score"],INCUMBENT_ZERO_ERROR_DQI))
    results["admissible_dqi_research_candidate"]=all(checks)
    results["combined_score_measured"]=False;results["submitted"]=False
    (out/"measurement.json").write_text(json.dumps(results,indent=2));print(json.dumps(results,indent=2))
if __name__=="__main__":main()
