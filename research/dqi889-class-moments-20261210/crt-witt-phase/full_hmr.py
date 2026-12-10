"""Generate or replay the 889Q HMR variant without extracting a large raw KMB."""
import argparse
from contextlib import contextmanager
import ctypes as ct
from ctypes import wintypes
import gc
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from uuid import uuid4

import numpy as np
import zstandard

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / 'source'
sys.path[:0] = [str(SOURCE), str(SOURCE / 'runtime')]
from full_tape import HEADER, PACKET, PROJECT, Reader, geometries, raw_tape
from splice_2abc import PARENT, scan
from kmb_zip_stream import canonical_sha256, win_api, CHUNK, load_zip
import score_native256 as native
import measure


def generate(parent, builder, layout, sink):
    meta = layout['parent_header']
    head = (bytes.fromhex(meta[0]), *meta[1:])
    old, cut, omit = (geometries(x) for x in (head[5:], layout['prefix'], layout['removed']))
    sizes = [0, *layout['fragment_planes']]
    dimensions = [sizes[1], sizes[2]//4, sizes[5]//4, sizes[7]//4, sizes[8]//4, sizes[9]//4, 0, 0, 0]
    total = [a-b+c for a,b,c in zip(head[5:], layout['removed'], dimensions, strict=True)]
    bits = head[3] + layout['fragment_bits'] - measure.SPEC.m*measure.SPEC.degree
    digest = hashlib.sha256()
    def write(block):
        digest.update(block)
        sink(block)

    with raw_tape(parent) as source:
        reader = Reader(source)
        if HEADER.unpack(reader.read(HEADER.size)) != head:
            raise ValueError('parent metadata changed')
        write(HEADER.pack(*head[:3], bits, head[4], *total))
        for _ in range(head[4]):
            size = reader.packet(0)
            write(PACKET.pack(0, size))
            reader.transfer(size, write)
        for plane in range(1, 10):
            reader.packet(plane, old[plane])
            write(PACKET.pack(plane, old[plane]-omit[plane]+sizes[plane]))
            reader.transfer(cut[plane], write)
            reader.transfer(omit[plane])
            count = 0
            with subprocess.Popen([str(builder), str(plane)], stdout=subprocess.PIPE) as generator:
                while block := generator.stdout.read(CHUNK):
                    count += len(block)
                    if plane in (8, 9):
                        words = np.frombuffer(block, dtype='<u4').copy()
                        if np.any(words >= layout['fragment_bits']):
                            raise ValueError('decoder emitted an out-of-range classical address')
                        boundary = measure.SPEC.m*measure.SPEC.degree
                        words[words >= boundary] += head[3] - boundary
                        block = words.tobytes()
                    write(block)
                if generator.wait() or count != sizes[plane]:
                    raise RuntimeError(f'decoder column {plane} has the wrong size')
            reader.transfer(old[plane]-cut[plane]-omit[plane], write)
        for plane in (10, 11):
            size = reader.packet(plane)
            write(PACKET.pack(plane, size))
            reader.transfer(size, write)
        if reader.done() != PARENT:
            raise ValueError('uncompressed parent SHA-256 differs')
    receipt = dict(sha256=digest.hexdigest(), qubits=head[2], num_bits=bits, instructions=total[0],
                   static_paid=total[1], short_static_paid=dimensions[1], guard=PROJECT,
                   parent_sha256=PARENT, generator_sha256=measure.sha(builder))
    return receipt


def send(parent, builder, layout, address):
    api = win_api()
    pipe = api.CreateNamedPipeW(address, 2, 8, 1, CHUNK, CHUNK, 5000, None)
    if pipe == ct.c_void_p(-1).value:
        raise ct.WinError(ct.get_last_error())
    sent = wintypes.DWORD()
    try:
        print('ready', flush=True)
        if not api.ConnectNamedPipe(pipe, None) and ct.get_last_error() != 535:
            raise ct.WinError(ct.get_last_error())
        def write(block):
            if not api.WriteFile(pipe, ct.c_char_p(block), len(block), ct.byref(sent), None):
                raise ct.WinError(ct.get_last_error())
            if sent.value != len(block):
                raise OSError('short KMB pipe write')
        receipt = generate(parent, builder, layout, write)
        if not api.FlushFileBuffers(pipe):
            raise ct.WinError(ct.get_last_error())
    finally:
        api.DisconnectNamedPipe(pipe)
        api.CloseHandle(pipe)
    print(json.dumps(receipt), flush=True)


def via_pipe(args, operation, expected):
    pipe = r'\\.\pipe\gvqcc-witt-' + uuid4().hex
    command = [sys.executable, '-B', str(Path(__file__).resolve()), 'send', str(args.parent),
               str(args.builder), str(args.out), '--pipe', pipe]
    with subprocess.Popen(command, stdout=subprocess.PIPE, text=True) as process:
        try:
            if process.stdout.readline().strip() != 'ready':
                raise ValueError('KMB pipe did not initialize')
            result = operation(pipe)
            line, _ = process.communicate()
            if process.returncode or json.loads(line) != expected:
                raise ValueError('KMB pipe created a different circuit')
            return result
        finally:
            if process.poll() is None:
                process.terminate()
                process.wait()


@contextmanager
def stock_preflight(args, receipt):
    circuit = (load_zip(args.image, args.sha256, '-') if args.image else
               via_pipe(args, lambda pipe: measure.km.Circuit.from_file(pipe, format='kmb'), receipt))
    canonical_note = None
    try:
        canonical = canonical_sha256(circuit)
    except ValueError as error:
        canonical_note = str(error)
        print('Stock reserialization failed. Verifying the emitted raw sha and stock execution separately.',
              canonical_note, flush=True)
    else:
        if canonical != args.sha256:
            raise ValueError('stock KickMix changed the circuit serialization')
    wires = measure.match_interface(circuit)
    rows = []
    for salt in measure.SALTS:
        for start, sample, seed in measure.seed_pairs(args.sha256, salt, 2):
            values = measure.raw_batch(measure.km, circuit, wires, *measure.ordinary(sample), seed, stock=True)
            rows.append(dict(salt=salt, start=start, sample_seed=str(sample), measurement_seed=str(seed), **values))
            print('stock', repr(salt), start, values['value'], values['phase'], values['paid'], flush=True)
    measure.json_write(args.out/'stock.json',dict(sha256=args.sha256,qubits=circuit.num_qubits,
                                                 instructions=len(circuit),rows=rows,
                                                 static_counts=dict(circuit.operation_statistics()),
                                                 canonical_reserialized=canonical_note is None,
                                                 canonical_issue=canonical_note))
    yield


def runtime_context(args, receipt):
    import kmb_zip_stream
    normal = kmb_zip_stream.via_local_pipe
    try:
        def builder_pipe(_mode, callback, *_paths):
            return via_pipe(args, callback, receipt), receipt
        kmb_zip_stream.via_local_pipe = builder_pipe
        return native.Runtime(args.engine, args.out/'virtual.zst', args.shape, args.sha256)
    finally:
        kmb_zip_stream.via_local_pipe = normal


def make_shape(parent, receipt):
    shape = native.TapeShape.__new__(native.TapeShape)
    shape.num_qubits, shape.num_bits, shape.num_ops = (receipt[key] for key in ('qubits','num_bits','instructions'))
    shape.register_data = {}
    with raw_tape(parent) as source:
        import struct
        info = HEADER.unpack(source.read(HEADER.size))
        shape.num_registers = info[4]
        for _ in range(info[4]):
            tag, size, name_bytes, wires = struct.unpack('<QQII', source.read(24))
            if tag != 0 or size != 8 + name_bytes + 4*wires:
                raise ValueError('invalid register from parent')
            name = source.read(name_bytes).decode()
            addresses = struct.unpack(f'<{wires}I',source.read(4*wires))
            km = measure.km
            shape.register_data[name] = [km.q(x & 0x7fffffff) if x >> 31 else km.b(x) for x in addresses]
    # The runtime populates actual gate counts per shot. The stock preflight
    # independently establishes the static counts for verifier validation.
    measure.match_interface(shape)
    return shape


def export_image(args, layout):
    with args.raw_out.open('xb') as target:
        if args.raw_out.suffix == '.zst':
            with zstandard.ZstdCompressor(level=3, threads=3).stream_writer(target, closefd=False) as stream:
                return generate(args.parent,args.builder,layout,stream.write)
        return generate(args.parent,args.builder,layout,target.write)


def panels_complete(out, sha256, batches):
    run = out/'run.json'
    if not run.is_file() or json.loads(run.read_text(encoding='utf-8'))['sha256'] != sha256:
        return False
    for name, expected in (('paired.jsonl',batches),('forced.jsonl',8)):
        path = out/name
        if not path.is_file():
            return False
        with path.open(encoding='utf-8') as rows:
            if sum(1 for _ in rows) != expected:
                return False
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode',choices=('prepare','send','candidate','export'))
    parser.add_argument('parent',type=Path)
    parser.add_argument('builder',type=Path)
    parser.add_argument('out',type=Path)
    parser.add_argument('--pipe')
    parser.add_argument('--raw-out', type=Path)
    parser.add_argument('--image', type=Path, help='previously generated raw or compressed KMB')
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--batches',type=int,default=100)
    parser.add_argument('--resume-official',action='store_true')
    parser.add_argument('--engine',type=Path,default=SOURCE/'runtime'/'score_native256.dll')
    args = parser.parse_args()
    args.parent, args.builder, args.out = (p.resolve() for p in (args.parent,args.builder,args.out))
    args.out.mkdir(parents=True,exist_ok=True)
    layout_file = args.out/'layout.json'
    if args.mode == 'prepare':
        head, prefix, removed, _ = scan(args.parent)
        private, *planes = map(int, subprocess.check_output([str(args.builder),'0']).split())
        layout = dict(parent_header=[head[0].hex(),*head[1:]], prefix=prefix.tolist(), removed=removed.tolist(),
                      fragment_bits=private, fragment_planes=planes)
        measure.json_write(layout_file, layout)
        receipt = (export_image(args, layout) if args.raw_out is not None else
                   generate(args.parent,args.builder,layout,lambda _: None))
        measure.json_write(args.out/'build.json', receipt)
        print(receipt, flush=True)
        return
    layout = json.loads(layout_file.read_text(encoding='utf-8'))
    if args.mode == 'send':
        send(args.parent,args.builder,layout,args.pipe)
        return
    receipt = json.loads((args.out/'build.json').read_text(encoding='utf-8'))
    if args.mode == 'export':
        if args.raw_out is None:
            parser.error('export needs --raw-out')
        if export_image(args, layout) != receipt:
            raise ValueError('exported KMB does not match the build receipt')
        return
    if measure.version('kickmix') != '1.0.0' or measure.sha(args.engine) != measure.ENGINE_SHA:
        raise ValueError('KickMix or native engine identity changed')
    if measure.sha(Path(measure.official.__file__)) != measure.VERIFIER_SHA:
        raise ValueError('official verifier identity changed')
    args.sha256 = receipt['sha256']
    if not args.resume_official or not (args.out/'stock.json').exists():
        with stock_preflight(args, receipt):
            pass
    gc.collect()
    args.shape = native.TapeShape(args.image) if args.image else make_shape(args.parent,receipt)
    stats = json.loads((args.out/'stock.json').read_text(encoding='utf-8'))
    if stats['sha256'] != args.sha256 or stats['qubits'] != args.shape.num_qubits or stats['instructions'] != len(args.shape):
        raise ValueError('the stock witness belongs to a different circuit')
    args.shape.counts = native.OperationCounts(stats['static_counts'])
    backend = (native.Runtime(args.engine,args.image,args.shape,args.sha256) if args.image else
               runtime_context(args,receipt))
    with backend as runtime:
        runfile = args.out/'run.json'
        check_panels = not args.resume_official or not panels_complete(args.out,args.sha256,args.batches)
        measure.json_write(runfile,dict(sha256=args.sha256,width=args.shape.num_qubits,
            instructions=len(args.shape),kickmix='1.0.0',numpy=np.__version__,
            engine_sha256=measure.ENGINE_SHA,verifier_sha256=measure.VERIFIER_SHA,static_paid=receipt['static_paid']))
        if check_panels:
            measure.raw_panels(args,runtime,args.shape)
        measure.official_replay(args,runtime,args.shape)


if __name__ == '__main__':
    main()
