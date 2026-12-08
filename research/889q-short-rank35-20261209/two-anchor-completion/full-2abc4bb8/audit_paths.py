"""Identify repaired shots where the extra public-mask route cannot be active."""
import argparse
import json
from pathlib import Path

import numpy as np

from full_tape import RESCUE_CONTROLS
from measure import TABLES, digest_array, forced, ordinary, read_lines, unpack_hex


def field_product(a,b):
    values = TABLES.antilog[(TABLES.log[a]+TABLES.log[b])%4095]
    return np.where((a==0)|(b==0),0,values).astype(np.uint16)


def erasure_locator():
    locator = np.array([1],dtype=np.uint16)
    for root in TABLES.antilog[:34]:
        product = np.zeros(len(locator)+1,dtype=np.uint16)
        product[:-1] = field_product(locator,root)
        product[1:] ^= locator
        locator=product
    return locator


def admits_completion(syndrome,locator):
    residual = np.zeros((len(syndrome),36),dtype=np.uint16)
    for i,coefficient in enumerate(locator):
        residual ^= field_product(syndrome[:,i:i+36],coefficient)
    r0 = residual[:,0]
    inverse = np.where(r0==0,0,TABLES.antilog[(-TABLES.log[r0])%4095])
    ratio = field_product(residual[:,1],inverse)
    return (ratio!=0)&(residual[:,1:]==field_product(residual[:,:-1],ratio[:,None])).all(axis=1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('baseline',type=Path)
    parser.add_argument('candidate',type=Path)
    args = parser.parse_args()
    per_panel = {}
    locator=erasure_locator()
    for name in ('paired','forced'):
        before = read_lines(args.baseline/(name+'.jsonl'))
        after = read_lines(args.candidate/(name+'.jsonl'))
        report = dict(fixed_without_rescue_eligibility=0,fixed_with_rescue_eligibility=0,fixed_outside_chart=0)
        for group in range(8):
            report[str(group)] = dict(fixed_without_rescue_eligibility=0,fixed_with_rescue_eligibility=0)
        for a,b in zip(before,after,strict=True):
            if name=='paired':
                sy,mask,truth = ordinary(int(a['sample_seed']))
                labels = np.zeros(len(sy),dtype=np.uint8)
            else:
                sy,mask,truth,labels = forced(a['batch'])
            check = digest_array(sy.astype('<u2'),mask.astype('<u2'),truth)
            assert check == a['input_sha256'] == b['input_sha256']
            eligible = np.logical_and.reduce([((mask[:,bit//12] >> (bit%12)) & 1)==0 for bit in RESCUE_CONTROLS])
            fixed = unpack_hex(a['error_bits']) & ~unpack_hex(b['error_bits'])
            report['fixed_without_rescue_eligibility'] += int((fixed & ~eligible).sum())
            report['fixed_with_rescue_eligibility'] += int((fixed & eligible).sum())
            report['fixed_outside_chart'] += int((~admits_completion(sy[fixed],locator)).sum())
            for group in range(8):
                report[str(group)]['fixed_without_rescue_eligibility'] += int((fixed & ~eligible & (labels==group)).sum())
                report[str(group)]['fixed_with_rescue_eligibility'] += int((fixed & eligible & (labels==group)).sum())
        per_panel[name] = report
    (args.candidate/'repair-path-audit.json').write_text(json.dumps(per_panel,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(per_panel))


if __name__ == '__main__':
    main()
