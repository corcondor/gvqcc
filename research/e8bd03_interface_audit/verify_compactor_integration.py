"""Compose pinned PR388's physical compiler with serialized 900Q components.

The compiler assumes undeclared quantum wires start at zero. These components
allow arbitrary data on q0..839, so adding the complete input-register metadata
is mandatory. Workspace q840..899 is clean. This is NOT a full decoder splice.
Windows needs file-mapping and binary stdout adapters. The separate semantic
repair retains every original RESET and its condition, even for known-zero data.
"""
import hashlib
import io
import json
import os
from pathlib import Path
import shutil
import struct
import subprocess
import sys
import time
import zipfile

import kickmix as km
import numpy as np
import sparse_guard as G
import toeplitz_pipeline as T

ROOT = Path(__file__).resolve().parent
HEAD = 'b7fe865b2a42b38362ed334dc702ca32f6f5944d'
PREFIX = 'research/dqi_exact30_product_reuse/'


def prepare():
    index = json.loads((ROOT/'audit_index.json').read_text(encoding='utf-8'))
    assert next(r['head'] for r in index['rows'] if r['number'] == 388) == HEAD
    work = ROOT / 'donor_work' / 'pr388-integration'
    work.mkdir(parents=True, exist_ok=True)
    manifest = []
    with zipfile.ZipFile(ROOT / 'evidence/pr388/changed_sources.zip') as z:
        for name in z.namelist():
            if not name.startswith(PREFIX):
                continue
            data = z.read(name)
            target = work / name[len(PREFIX):]
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(data)
            manifest.append(dict(path=name, sha256=hashlib.sha256(data).hexdigest()))
    if os.name == 'nt':
        p = work / 'native.hpp'
        text = p.read_text(encoding='utf-8')
        text = text.replace('#include <sys/mman.h>', '#ifndef NOMINMAX\n#define NOMINMAX\n#endif\n#include <windows.h>\n#include <io.h>')
        old = ('int fd=open(p.c_str(),O_RDONLY);assert(fd>=0);struct stat st;'
               'fstat(fd,&st);size=st.st_size;data=(char*)mmap(nullptr,size,'
               'PROT_READ,MAP_PRIVATE,fd,0);assert(data!=MAP_FAILED);close(fd);')
        new = ('HANDLE file=CreateFileA(p.c_str(),GENERIC_READ,FILE_SHARE_READ,nullptr,'
               'OPEN_EXISTING,FILE_ATTRIBUTE_NORMAL,nullptr);assert(file!=INVALID_HANDLE_VALUE);'
               'LARGE_INTEGER bytes;assert(GetFileSizeEx(file,&bytes));size=bytes.QuadPart;'
               'HANDLE mapping=CreateFileMappingA(file,nullptr,PAGE_READONLY,0,0,nullptr);'
               'assert(mapping);data=(char*)MapViewOfFile(mapping,FILE_MAP_READ,0,0,0);'
               'assert(data);CloseHandle(mapping);CloseHandle(file);')
        assert old in text
        p.write_text(text.replace(old, new), encoding='utf-8')
        p = work / 'compact.cpp'
        text = p.read_text(encoding='utf-8')
        old = 'int main(int argc,char**argv){'
        assert old in text
        p.write_text(text.replace(old, old + '_setmode(_fileno(stdout),_O_BINARY);'), encoding='utf-8')
    compiler = shutil.which('g++')
    assert compiler, 'A C++17 compiler is required'
    exe = work / ('compact.exe' if os.name == 'nt' else 'compact')
    flags = []
    # This host's TDM installation also contains old 32-bit headers in /include.
    target_headers = Path(compiler).parent.parent/'x86_64-w64-mingw32/include'
    if os.name == 'nt' and target_headers.is_dir():
        base = Path(compiler).parent.parent/'lib/gcc/x86_64-w64-mingw32'
        versions = sorted(p for p in base.iterdir() if (p/'include/c++').is_dir())
        assert versions
        base = versions[-1]
        headers = [base/'include/c++', base/'include/c++/x86_64-w64-mingw32',
                   base/'include/c++/backward', base/'include', base/'include-fixed', target_headers]
        flags = ['-nostdinc'] + [arg for p in headers for arg in ('-isystem', str(p))]
    def build(target):
        subprocess.run([compiler, *flags, '-O2', '-std=c++17', str(work/'compact.cpp'), '-o', str(target)], check=True)
    build(exe)
    # The donor witness fixture does not touch the header's highest Q/B index.
    # Native KickMix requires that index to occur. Identity padding fixes the
    # fixture's serialization only; compiler logic and paid count are unchanged.
    native_check = work/'check_native_padded.py'
    text = (work/'check.py').read_text(encoding='utf-8')
    old = 'def write(path,gs):\n'
    assert old in text
    text = text.replace(old, old + '    gs=list(gs)+[gate(17,Q-1),gate(17,Q-1),gate(66,m=B-1),gate(66,m=B-1)]\n')
    text = text.replace('if args.native:native(a,b)', "if args.native:\n                print('native fixture',i,flush=True)\n                native(a,b)")
    text = text.replace('assert all(np.array_equal(a,b) for a,b in zip(*out))',
                        "assert all(np.array_equal(a,b) for a,b in zip(*out)), [int(np.count_nonzero(a!=b)) for a,b in zip(*out)]")
    native_check.write_text(text, encoding='utf-8')
    tests=[]
    for script, args, label in [(work/'check.py', [], 'independent'), (native_check, ['--native'], 'native-padded')]:
        r = subprocess.run([sys.executable, str(script), str(exe), *args],
                           capture_output=True, text=True, timeout=180)
        (ROOT/'logs'/f'compactor-donor-{label}.log').write_text(r.stdout+r.stderr, encoding='utf-8')
        if label == 'independent':
            assert r.returncode == 0, r.stdout+r.stderr
        tests.append(dict(label=label,exit_code=r.returncode,source='original donor compiler',
                          log=f'logs/compactor-donor-{label}.log'))
    # The native reducer isolates a deleted RESET as the sole instruction
    # difference. RESET affects SDK execution history even if its value is zero.
    p=work/'affine.hpp';text=p.read_text(encoding='utf-8')
    old='auto h=f.step(g,c,a.f.back().mode);if(!h)return nullopt;return a.step(*h);'
    new='auto h=f.step(g,c,a.f.back().mode);if((g.op&127)==18){a.step(g);return g;}if(!h)return nullopt;return a.step(*h);'
    assert text.count(old)==1
    p.write_text(text.replace(old,new),encoding='utf-8')
    exe=work/('compact-fixed.exe' if os.name=='nt' else 'compact-fixed');build(exe)
    r=subprocess.run([sys.executable,str(native_check),str(exe),'--native'],
                     capture_output=True,text=True,timeout=180)
    (ROOT/'logs/compactor-donor-reset-preserved.log').write_text(r.stdout+r.stderr,encoding='utf-8')
    assert r.returncode==0,r.stdout+r.stderr
    tests.append(dict(label='native-reset-preserved',exit_code=r.returncode,
                      source='donor compiler with explicit RESET preservation',
                      log='logs/compactor-donor-reset-preserved.log'))
    return work, exe, manifest, tests


def registered(raw, quantum_inputs, public_bits):
    """Declare arbitrary inputs; leave only the stated workspace clean."""
    assert struct.unpack_from('<I', raw, 28)[0] == 0
    def packet(name, indices):
        name = name.encode()
        body = struct.pack('<II', len(name), len(indices)) + name
        body += struct.pack('<'+'I'*len(indices), *indices)
        return struct.pack('<QQ', 0, len(body)) + body
    header = bytearray(raw[:104])
    struct.pack_into('<I', header, 28, 2)
    return bytes(header) + packet('S', [i | (1<<31) for i in quantum_inputs]) + packet('E', list(public_bits)) + raw[104:]


def dump(c):
    f = io.BytesIO()
    c.to_file(f, format='kmb')
    return f.getvalue()


def metadata(raw):
    pos = 104
    regs = []
    ops = None
    while pos < len(raw):
        tag, size = struct.unpack_from('<QQ', raw, pos)
        pos += 16
        value = raw[pos:pos+size]
        assert len(value) == size
        pos += size
        if tag == 0:
            regs.append(value.hex())
        if tag == 1:
            ops = value
    assert pos == len(raw) and ops is not None
    return regs, ops


def main():
    work, exe, manifest, tests = prepare()
    rng = np.random.default_rng(20261129)
    shots = 512
    initial = rng.integers(0, 2, (900, shots), dtype=np.uint8).astype(bool)
    initial[840:] = False
    # Singular leading coefficient, all-zero operands, and dirty outputs.
    initial[:12, :128] = False
    initial[:204, :8] = False
    initial[204:408, 8:16] = False
    masks = rng.integers(0, 2, (204, shots), dtype=np.uint8).astype(bool)
    q = km.array([km.q(i) for i in range(900)])
    rows = []
    for mode in ('schoolbook', 'interpolated', 'phase_only', 'guard32'):
        if mode == 'guard32':
            inputs = list(range(1,840)) + [899]
            workspace = [0] + list(range(840,899))
            raw, _ = G.compile_guard(32, syndrome=inputs, workspace=workspace)
            state = rng.integers(0, 2, (900, shots), dtype=np.uint8).astype(bool)
            state[workspace] = False
            state[inputs, :128] = False
            public = rng.integers(0, 2, (1, shots), dtype=np.uint8).astype(bool)
            observer = None
        else:
            inputs = list(range(840))
            c, _ = T.compile_map(17, mode)
            raw = dump(c)
            state = initial
            public = masks
            observer = T.phase_target(17)
        raw = registered(raw, inputs, range(len(public)))
        before = work/f'{mode}.kmb'
        after = work/f'{mode}.compact.kmb'
        before.write_bytes(raw)
        started = time.monotonic()
        with after.open('wb') as f:
            result = subprocess.run([str(exe), str(before), '--emit'], stdout=f,
                                    stderr=subprocess.PIPE, timeout=180)
        log = result.stderr.decode(errors='replace').replace('\r\n', '\n')
        (ROOT/'logs'/f'compactor-{mode}.log').write_text(log, encoding='utf-8')
        assert result.returncode == 0, log
        new = after.read_bytes()
        old_regs, old_ops = metadata(raw)
        new_regs, new_ops = metadata(new)
        assert old_regs == new_regs
        assert old_ops.count(80) == new_ops.count(80)
        for op in (1, 18, 129, 146):
            assert old_ops.count(op) == new_ops.count(op), ('scope/reset changed', op)
        old_c = km.Circuit.from_file(before, format='kmb')
        new_c = km.Circuit.from_file(after, format='kmb')
        assert old_c.num_qubits == new_c.num_qubits == 900
        bits = old_c.num_bits
        assert bits == new_c.num_bits
        classical = np.zeros((bits, shots), dtype=bool)
        classical[:len(public)] = public
        b = km.array([km.b(i) for i in range(bits)])
        for seed in (1701, 9701, 20261129):
            snapshots = []
            costs = []
            for compiled in (old_c, new_c):
                sim = km.Simulator(batch_size=shots, seed=seed, counting_operations=True)
                sim.use_same_registers_as(compiled)
                sim.write_across_shots(q, state)
                sim.write_across_shots(b, classical)
                sim.do(compiled)
                values = [sim.read_across_shots(q), sim.read_across_shots(b),
                          sim.read_phase_flipped_across_shots()]
                if observer is not None:
                    sim.do(observer)
                    if mode != 'phase_only':
                        sim.do(compiled)
                    values += [sim.read_across_shots(q), sim.read_across_shots(b),
                               sim.read_phase_flipped_across_shots()]
                    assert np.array_equal(values[-3], state)
                else:
                    assert np.array_equal(values[0], state)
                snapshots.append(values)
                costs.append(int(sim.operation_statistics().num_toffoli_like))
            assert all(np.array_equal(a, b) for a, b in zip(*snapshots))
            assert costs[1] <= costs[0]
            row = dict(mode=mode, seed=seed, shots=shots, qubits=900,
                       declared_quantum_inputs=840, clean_workspace=60,
                       before_paid=int(old_c.operation_statistics().num_toffoli_like),
                       after_paid=int(new_c.operation_statistics().num_toffoli_like),
                       before_instructions=len(old_ops), after_instructions=len(new_ops),
                       hmr_preserved=old_ops.count(80), value_phase_all_bits_errors=0,
                       executed_paid_before=costs[0], executed_paid_after=costs[1],
                       before_sha256=hashlib.sha256(raw).hexdigest(),
                       after_sha256=hashlib.sha256(new).hexdigest())
            rows.append(row)
            print(json.dumps(row), flush=True)
        print(f'{mode}: {time.monotonic()-started:.2f} seconds', flush=True)
    receipt = dict(scope='PR388 compiler composed with 900Q components; no complete decoder claim',
                   donor_pr=388, donor_head=HEAD, original_sources=manifest,
                   portability_changes='Windows read-only file mapping, binary stdout, target headers',
                   semantic_repair='Retain every original RESET including its condition; update both abstract domains',
                   donor_regression_tests=tests,
                   unique_inputs=shots, rows=rows,
                   limitation='A full physical decoder seam and matched full-circuit panels remain necessary.')
    (ROOT/'compactor_integration_receipt.json').write_text(json.dumps(receipt, indent=2)+'\n', encoding='utf-8')


if __name__ == '__main__':
    main()
