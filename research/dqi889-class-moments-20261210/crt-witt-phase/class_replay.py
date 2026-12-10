"""Replay all ranks and class occupancies through the complete short branch."""
import argparse
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / 'source'
sys.path[:0] = [str(SOURCE),str(SOURCE / 'runtime')]
from divisor_fraction_replay import CASE_SEED, DISPATCH, DLL, ROUTER_SHA, cases, extract_router, masks_for_short
from measure import LANES, Runtime, TABLES, TapeShape, json_write, match_interface, ordinary, raw_batch, unpack_hex


def class_inputs(masks):
    rng = np.random.default_rng(625696993)
    sy = np.zeros((LANES,70),dtype=np.uint16)
    mask = masks[np.arange(LANES)%len(masks)]
    phases = np.zeros(LANES,dtype=bool)
    orders = np.arange(1,71)[:,None]
    history = []
    coverage = [(w,n) for n in range(8) for w in range(n,36)]
    # The rank sweep tests every weight independently. Keep each occupancy
    # represented in this second, fixed-size batch.
    coverage = coverage[:LANES-8] + coverage[-8:]
    for lane,(weight,count) in enumerate(coverage):
        label = int(rng.integers(585))
        group = (-label-585*np.arange(7))%4095
        complement = np.setdiff1d(np.arange(4095),group,assume_unique=True)
        points = np.r_[rng.choice(group,count,replace=False),
                       rng.choice(complement,weight-count,replace=False)]
        values = rng.integers(1,4096,size=weight,dtype=np.uint16)
        if weight:
            sy[lane] = np.bitwise_xor.reduce(TABLES.antilog[
                (TABLES.log[values]+orders*points)%4095],axis=1)
        phases[lane] = sum(int(v).bit_count() for v in mask[lane,points]&values)%2 == 1
        history.append((weight,count,label))
    return sy,mask,phases,history


def scored(row, label):
    value = unpack_hex(row['value_bits'])
    wrong = unpack_hex(row['error_bits']) & ~value
    return [dict(case=case,phase_error=bool(wrong[i]),value_error=bool(value[i]))
            for i,case in enumerate(label)]


def selected_masks(parent, output):
    shape = TapeShape(parent)
    if len(shape) == DISPATCH:
        return masks_for_short(parent,shape)
    with TemporaryDirectory(prefix='dqi-class-router-',dir=output.parent) as scratch:
        router = Path(scratch)/'router.kmb.zst'
        extract_router(parent,router)
        return masks_for_short(router,TapeShape(router))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('tape',type=Path)
    cli.add_argument('sha256')
    cli.add_argument('router',type=Path,help='pinned selector prefix or original parent')
    cli.add_argument('out',type=Path)
    cli.add_argument('weight33',type=Path)
    cli.add_argument('weight32',type=Path)
    args = cli.parse_args()
    witness33 = json.loads(args.weight33.read_text(encoding='utf-8'))['pr678']
    witnesses = [dict(witness33,lane=witness33['witness_lane'],weight=33)]
    witnesses.extend(json.loads(args.weight32.read_text(encoding='utf-8')))
    for saved in witnesses:
        if not {'sample_seed','measurement_seed','lane'} <= saved.keys():
            cli.error('each witness needs its original sample seed, measurement seed and lane')
    masks = selected_masks(args.router,args.out)
    shape = TapeShape(args.tape)
    interface = match_interface(shape)
    rank_rows, rank_cases, witness_rows = [], [], []
    with Runtime(DLL,args.tape,shape,args.sha256) as rt:
        for start, labels, sy, m, expected in cases(masks):
            seed = CASE_SEED + start
            row = raw_batch(rt,shape,interface,sy,m,expected,seed)
            rank_rows.append(dict(start=start,measurement_seed=seed,**row))
            rank_cases.extend(scored(row,labels))
            print('short rank and leading-zero cases',start,len(labels),row['value'],row['phase'],flush=True)
        sy,m,expected,labels = class_inputs(masks)
        class_seed = 51524603
        class_row = raw_batch(rt,shape,interface,sy,m,expected,class_seed)
        class_cases = scored(class_row,labels)
        print('short coset occupancy cases',class_row['value'],class_row['phase'],flush=True)
        for saved in witnesses:
            sample = int(saved['sample_seed'])
            seed = int(saved['measurement_seed'])
            lane = saved['lane']
            sy,m,expected = ordinary(sample)
            row = raw_batch(rt,shape,interface,sy,m,expected,seed)
            value = bool(unpack_hex(row['value_bits'])[lane])
            phase = bool(unpack_hex(row['raw_phase_bits'])[lane] != expected[lane])
            witness_rows.append(dict(sample_seed=str(sample),measurement_seed=str(seed),lane=lane,
                                     weight=saved.get('weight',32),value_error=value,phase_mismatch=phase,batch=row))
            print('stored witness',saved.get('weight',32),lane,value,phase,flush=True)
    if len(rank_cases) != 631 or {row['case'][1] for row in class_cases} != set(range(8)):
        raise ValueError('missing weights, leading-zero lengths or occupancy classes')
    json_write(args.out,dict(sha256=args.sha256,router_sha256=ROUTER_SHA,rank_cases=rank_cases,
                            rank_batches=rank_rows,occupancy_cases=class_cases,
                            occupancy_batch=dict(measurement_seed=class_seed,**class_row),witnesses=witness_rows))


if __name__ == '__main__':
    main()
