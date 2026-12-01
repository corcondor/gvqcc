#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Exact r3262 transplant. No submission, no approximation.
Pass the original ZIP or original unpacked package directory and official
competition verifier root. The inherited assembler performs official verification.
Preserve the Apache-2.0 NOTICE from merge.py and LICENSE.txt.
"""
import argparse,base64,hashlib,json,lzma,tempfile,zipfile
from pathlib import Path
import merge
from build_deferred import reconstruct
PIN=json.loads(Path(__file__).with_name('r3262_exact_pins.json').read_text())
PINS=PIN['pins']
TARGET='c04bf1d09ff7e51bede10680cdeef79e87781dfa5c179fa2bea34f28a4cafa87'
SOURCE='https://www.kaggle.com/code/mizeroluckygall/quantum-circuits-33-40-deferred-phase-repair'
merge.DONOR_SHA=TARGET
merge.donor=lambda: reconstruct(lzma.decompress(base64.b64decode(merge.DONOR_B64,validate=True)))
def check_zip(path):
    with zipfile.ZipFile(path) as z:
        names=[x.filename for x in z.infolist() if not x.is_dir()]
        if len(names)!=18 or set(names)!=set(PINS):raise ValueError('Wrong archive members')
        for name,digest in PINS.items():
            with z.open(name) as f:
                if hashlib.file_digest(f,'sha256').hexdigest()!=digest:raise ValueError('Wrong member: '+name)
def assemble(base,comp,output):
    check_zip(base)
    merge.assemble(base.resolve(),comp.resolve(),output.resolve())
    receipt_path=output.with_suffix('.receipt.json')
    report=json.loads(receipt_path.read_text())
    report['source']=SOURCE
    report['donor_sha256']=TARGET
    receipt_path.write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--base',type=Path);g.add_argument('--base-dir',type=Path)
    p.add_argument('--competition',required=True,type=Path);p.add_argument('--output',required=True,type=Path);a=p.parse_args()
    if a.base:assemble(a.base,a.competition,a.output)
    else:
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/'r3262-original.zip'
            with zipfile.ZipFile(path,'w',zipfile.ZIP_STORED) as z:
                for name in PINS:
                    member=a.base_dir/name
                    with member.open('rb') as f:
                        if hashlib.file_digest(f,'sha256').hexdigest()!=PINS[name]:raise ValueError('Wrong member: '+name)
                    z.write(member,name)
            assemble(path,a.competition,a.output)
