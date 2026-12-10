"""Verify every weight and every initial pivot length on the connected short arm."""

import argparse
from contextlib import contextmanager
import json
from pathlib import Path
import struct
import sys
from tempfile import TemporaryDirectory

import numpy as np
import zstandard

HERE = Path(__file__).resolve().parent
from full_tape import CHUNK, HEADER, PACKET, Reader, geometries, opcode_shapes, raw_tape
from splice_2abc import PARENT
sys.path.insert(0, str(HERE / 'runtime'))
from measure import (LANES, TABLES, Runtime, TapeShape, bits_low_memory, digest_array, json_write,
                     km, match_interface, ordinary, raw_batch, sha, unpack_hex)


ROUTER_SHA = 'f04ac58d047a1bba3ab16f0e1192ce60b5b45846776544f8f691eb63539969a2'
ROUTER_SEED = 3715046189
CASE_SEED = 660693
MASK_BITS = 4095 * 12
SHORT_GUARD = 217934
DISPATCH = 53147388
DLL = HERE / 'runtime' / 'score_native256.dll'


@contextmanager
def create_router_file(destination):
    with destination.open('xb') as target:
        if destination.suffix.lower() == '.zst':
            with zstandard.ZstdCompressor(level=3).stream_writer(target,closefd=False) as output:
                yield output
        else:
            yield target


def extract_router(parent, destination):
    """Rebuild the previously pinned classical prefix from the original full KMB."""
    with raw_tape(parent) as source:
        r = Reader(source)
        head = HEADER.unpack(r.read(HEADER.size))
        resident = geometries(head[5:])
        for _ in range(head[4]):
            r.transfer(r.packet(0))
        r.packet(1,resident[1])
        remaining = DISPATCH
        counts = np.zeros(9,dtype=np.int64)
        while remaining:
            segment = r.read(min(remaining,CHUNK))
            if not np.isin(np.frombuffer(segment,dtype=np.uint8),[1,64,65,66,129,192,193,194]).all():
                raise ValueError('unexpected quantum or measurement instruction before dispatch')
            counts += opcode_shapes(np.frombuffer(segment,dtype=np.uint8))
            remaining -= len(segment)
        if r.read(1) != bytes([129]):
            raise ValueError('the dispatch guard instruction has moved')
    lengths = geometries(counts)
    with raw_tape(parent) as source, create_router_file(destination) as output:
        r = Reader(source)
        r.read(HEADER.size)
        output.write(HEADER.pack(*head[:5],*counts))
        for _ in range(head[4]):
            length = r.packet(0)
            output.write(PACKET.pack(0,length))
            r.transfer(length,output.write)
        for column in range(1,10):
            r.packet(column,resident[column])
            output.write(PACKET.pack(column,lengths[column]))
            r.transfer(lengths[column],output.write)
            tail = resident[column]-lengths[column]
            if column == 9:
                if struct.unpack('<I',r.read(4))[0] != 217918:
                    raise ValueError('the original dispatch condition has changed')
                tail -= 4
            r.transfer(tail)
        output.write(PACKET.pack(10,0)+PACKET.pack(11,8)+bytes(8))
        for column in (10,11):
            r.transfer(r.packet(column))
        if r.done() != PARENT:
            raise ValueError('parent SHA-256 differs')


def masks_for_short(router, shape):
    """Read the verified parent selector with fresh public masks and zero syndrome."""
    if router.suffix.lower() == '.kmb' and sha(router) != ROUTER_SHA:
        raise ValueError('the selector prefix SHA-256 differs')
    rng = np.random.default_rng(ROUTER_SEED)
    masks = rng.integers(0,4096,size=(LANES,4095),dtype=np.uint16)
    syndromes = np.zeros((LANES,70),dtype=np.uint16)
    s = km.array(list(match_interface(shape)[0]))
    m = km.array([km.b(i) for i in range(MASK_BITS)] + [km.b(SHORT_GUARD)])
    with Runtime(DLL, router, shape, ROUTER_SHA) as rt:
        sim = rt.Simulator(batch_size=LANES, debug_print=False, counting_operations=True, seed=ROUTER_SEED)
        sim.use_same_registers_as(shape)
        sim.write_across_shots(s,bits_low_memory(syndromes,12))
        sim.write_across_shots(m,np.pad(bits_low_memory(masks,12),((0,1),(0,0))))
        sim.do(shape)
        accepted = np.unpackbits(sim.b[-1],bitorder='little').astype(bool)
    if not np.any(accepted):
        raise ValueError('no mask selected the short branch')
    return masks[accepted]


def cases(masks):
    labels = [(0,0)] + [(w,l) for w in range(1,36) for l in range(1,w+1)]
    rng = np.random.default_rng(CASE_SEED)
    rng.shuffle(labels)
    log, exp = TABLES.log, TABLES.antilog
    for start in range(0,len(labels),LANES):
        tested = labels[start:start+LANES]
        sy = np.zeros((LANES,70), dtype=np.uint16)
        mask = masks[(start+np.arange(LANES)) % len(masks)]
        expected = np.zeros(LANES,dtype=bool)
        for lane,(w,l) in enumerate(tested):
            if not w:
                continue
            indexes = rng.choice(4095,w,replace=False)
            a = exp[indexes]
            squares = a[:,None] ^ a[None,:]
            np.fill_diagonal(squares,1)
            scale = int(rng.integers(4095))
            # Residues x^(w-l)/prod(x-y) force the first l-1 moments
            # to vanish. Divide by x to obtain the submitted amplitudes.
            coeff = exp[(scale+(w-l-1)*indexes - log[squares].sum(axis=1)) % 4095]
            sy[lane] = np.bitwise_xor.reduce(exp[(log[coeff] + np.arange(1,71)[:,None]*indexes)%4095],axis=1)
            if sy[lane,:l-1].any() or sy[lane,l-1] != exp[scale]:
                raise ValueError('the constructed singular case has a different pivot')
            expected[lane] = sum(int(x).bit_count() for x in mask[lane,indexes] & coeff) % 2 == 1
        yield start,tested,sy,mask,expected


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('tape',type=Path)
    p.add_argument('sha256')
    p.add_argument('router',type=Path,help='pinned router prefix or the compressed parent KMB')
    p.add_argument('out',type=Path)
    p.add_argument('weight33',type=Path)
    p.add_argument('weight32',type=Path)
    args = p.parse_args()
    router_shape = TapeShape(args.router)
    if len(router_shape) == DISPATCH:
        masks = masks_for_short(args.router,router_shape)
    else:
        with TemporaryDirectory(prefix='dqi-router-') as directory:
            prefix = Path(directory)/'router.kmb'
            extract_router(args.router,prefix)
            masks = masks_for_short(prefix,TapeShape(prefix))
    shape = TapeShape(args.tape)
    wires = match_interface(shape)
    scored, rows, witnesses = [], [], []
    with Runtime(DLL,args.tape,shape,args.sha256) as runtime:
        for start,labels,s,m,expected in cases(masks):
            seed = CASE_SEED + start
            result = raw_batch(runtime,shape,wires,s,m,expected,seed)
            value = unpack_hex(result['value_bits'])
            phase = unpack_hex(result['error_bits']) & ~value
            for i,(w,l) in enumerate(labels):
                scored.append(dict(weight=w,pivot_length=l,value_error=bool(value[i]),phase_error=bool(phase[i])))
            rows.append(dict(start=start,selected_cases=len(labels),measurement_seed=seed,**result))
            print('short branch',start,len(labels),result['value'],result['phase'],result['paid']//LANES,flush=True)
        for weight,witness in ((33,args.weight33),(32,args.weight32)):
            reference = json.loads(witness.read_text(encoding='utf-8'))
            row = reference['pr678'] if weight == 33 else reference
            data, seed = int(row['sample_seed']),int(row['measurement_seed'])
            s,m,expected = ordinary(data)
            result = raw_batch(runtime,shape,wires,s,m,expected,seed)
            lane = row['witness_lane']
            witnesses.append(dict(weight=weight,lane=lane,value_error=bool(unpack_hex(result['value_bits'])[lane]),
                                  phase_mismatch=bool(unpack_hex(result['raw_phase_bits'])[lane] != expected[lane]),
                                  sample_seed=str(data),measurement_seed=str(seed),**result))
    if len({(row['weight'],row['pivot_length']) for row in scored}) != 631:
        raise ValueError('weight/pivot coverage is incomplete')
    json_write(args.out,dict(sha256=args.sha256,router_sha256=ROUTER_SHA,case_seed=CASE_SEED,
                            router_seed=ROUTER_SEED,selected_mask_count=len(masks),
                            selected_masks_sha256=digest_array(masks),cases=scored,batches=rows,witnesses=witnesses))


if __name__ == '__main__':
    main()
