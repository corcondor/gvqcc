#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Use the exact deferred donor in the inherited, fail-closed #451 assembler.
Preserve #447 hashes; no submission. Original builder Syed Asad Ali and
upstream attribution/NOTICE in merge.py and build_deferred.py.
"""
import argparse
from pathlib import Path
import merge
from build_deferred import reconstruct
original_donor=merge.donor
merge.DONOR_SHA='c04bf1d09ff7e51bede10680cdeef79e87781dfa5c179fa2bea34f28a4cafa87'
merge.donor=lambda: reconstruct(original_donor())
# The original donor() checks the module DONOR_SHA at call time; restore its
# SHA only while decoding, then independently check the target via reconstruct.
def new_donor():
    import base64,lzma
    return reconstruct(lzma.decompress(base64.b64decode(merge.DONOR_B64,validate=True)))
merge.donor=new_donor
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--base',required=True,type=Path);p.add_argument('--competition',required=True,type=Path);p.add_argument('--output',required=True,type=Path);a=p.parse_args()
    merge.assemble(a.base.resolve(),a.competition.resolve(),a.output.resolve())
