"""Rebuild the measured 900Q KMB from the exact parent and a compact delta ZIP."""

import argparse
from contextlib import ExitStack
import hashlib
import json
from pathlib import Path
import struct
import zipfile


PACKET = struct.Struct('<QQ')
SPLICE = struct.Struct('<QQQ')
CHUNK = 4 << 20


def apply_delta(source, emit, archive):
    manifest = json.loads(archive.read('manifest.json'))
    parent, candidate = hashlib.sha256(), hashlib.sha256()

    def emit_checked(data):
        candidate.update(data)
        emit(data)

    def transfer(size, sink=None):
        while size:
            data = source.read(min(size, CHUNK))
            if not data:
                raise ValueError('truncated parent KMB')
            parent.update(data)
            if sink is not None:
                sink(data)
            size -= len(data)

    def fixed(size):
        parts = []
        transfer(size, parts.append)
        return b''.join(parts)

    header = bytearray(fixed(104))
    struct.pack_into('<I', header, 24, manifest['classical_bits'])
    for i, tag in enumerate((1, 2, 5, 7, 8, 9)):
        length = manifest['sizes'][str(tag)]
        struct.pack_into('<Q', header, 32+8*i, length//(1 if tag == 1 else 4))
    emit_checked(header)
    register_count = struct.unpack_from('<I', header, 28)[0]
    for expected in [0]*register_count + list(range(1,12)):
        packet = fixed(PACKET.size)
        tag, size = PACKET.unpack(packet)
        if tag != expected:
            raise ValueError(f'expected parent packet {expected}, got {tag}')
        if not 1 <= tag <= 9:
            emit_checked(packet)
            transfer(size, emit_checked)
            continue
        new_size = manifest['sizes'][str(tag)]
        emit_checked(PACKET.pack(tag, new_size))
        cursor = 0
        actual = size
        with archive.open(f'plane-{tag}.bin') as patch:
            while record := patch.read(SPLICE.size):
                start, stop, length = SPLICE.unpack(record)
                if not cursor <= start <= stop <= size:
                    raise ValueError(f'invalid splice in packet {tag}')
                transfer(start-cursor, emit_checked)
                transfer(stop-start)
                data = patch.read(length)
                if len(data) != length:
                    raise ValueError(f'truncated splice in packet {tag}')
                emit_checked(data)
                actual += length - (stop-start)
                cursor = stop
        transfer(size-cursor, emit_checked)
        if actual != new_size:
            raise ValueError(f'output size mismatch in packet {tag}')
    if source.read(1) or parent.hexdigest() != manifest['parent_sha256']:
        raise ValueError('parent KMB does not match the pinned SHA-256')
    result = candidate.hexdigest()
    if result != manifest['sha256']:
        raise ValueError('rebuilt KMB does not match the measured SHA-256')
    return result


def rebuild(parent, delta, output):
    if output.exists():
        raise FileExistsError(output)
    pending = output.with_name(output.name+'.partial')
    created = False
    try:
        with ExitStack() as stack:
            if parent.suffix == '.zip':
                packed = stack.enter_context(zipfile.ZipFile(parent))
                source = stack.enter_context(packed.open('dqi.kmb'))
            else:
                source = stack.enter_context(parent.open('rb'))
            if parent.suffix == '.zst' or output.suffix == '.zst':
                import zstandard
            if parent.suffix == '.zst':
                decoder = zstandard.ZstdDecompressor(max_window_size=1<<30)
                source = stack.enter_context(decoder.stream_reader(source))
            archive = stack.enter_context(zipfile.ZipFile(delta))
            target = stack.enter_context(pending.open('xb'))
            created = True
            if output.suffix == '.zst':
                params = zstandard.ZstdCompressionParameters.from_level(5, window_log=29,
                                                                          enable_ldm=True, threads=0)
                target = stack.enter_context(zstandard.ZstdCompressor(compression_params=params)
                                             .stream_writer(target, closefd=False))
            digest = apply_delta(source, target.write, archive)
        pending.rename(output)
        return digest
    finally:
        if created and pending.is_file():
            pending.unlink()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('parent', 'delta', 'output'):
        parser.add_argument(name, type=Path)
    print(rebuild(**vars(parser.parse_args())))
