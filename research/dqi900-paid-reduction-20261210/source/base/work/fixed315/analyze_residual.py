"""Recover the recurrence of the corrupted syndrome in known official failures."""

import argparse
import json
from pathlib import Path
import struct
import sys

import zstandard as zstd

from compact_charts import PARENT_FILE, WORK, measure

sys.path.insert(0, str(WORK / 'base-8c8/checks'))
from gf_reference import berlekamp_massey, mul, power


def syndrome_wires(parent):
    registers = {}
    with parent.open('rb') as packed, zstd.ZstdDecompressor(max_window_size=1 << 30).stream_reader(packed) as raw:
        header = struct.unpack('<16s4I9Q', raw.read(104))
        for _ in range(header[4]):
            tag, size = struct.unpack('<QQ', raw.read(16))
            if tag != 0:
                raise ValueError('Missing syndrome register metadata')
            packet = raw.read(size)
            name_length, width = struct.unpack_from('<II', packet)
            name = packet[8:8+name_length].decode()
            registers[name] = struct.unpack_from(f'<{width}I', packet, 8+name_length)
    return [tuple(q & 0x7fffffff for q in registers[f'S{i}']) for i in range(70)]


def field_trace(value):
    trace = 0
    for _ in range(12):
        trace ^= value
        value = mul(value, value)
    return trace


def analyze(args):
    source = json.loads(args.diagnosis.read_text(encoding='utf-8'))
    observations = source['observations']
    wires = syndrome_wires(args.parent)
    rows = []
    for official, parent, identity in zip(source['official_cases'], observations['ancestor'],
                                          observations['identity'], strict=True):
        syndrome, _, _ = measure.ordinary(int(official['sample_seed']))
        for lane, changes in parent['changed']:
            flipped = set(changes)
            delta = [sum((q in flipped) << k for k, q in enumerate(word)) for word in wires]
            source_locator, _ = berlekamp_massey(syndrome[lane].tolist())
            output, _ = berlekamp_massey([a ^ b for a, b in zip(syndrome[lane].tolist(), delta, strict=True)])
            # The parent chooses between identity and reciprocal. These failures occur in only one.
            chart = 'identity' if identity['value'] else 'reciprocal'
            local = delta if chart == 'identity' else delta[::-1]
            recurrence, _ = berlekamp_massey(local)
            polynomial = recurrence[::-1]
            if len(polynomial) != 5 or polynomial[1] or polynomial[3]:
                raise ValueError('The residual does not have the expected squared quadratic factor')
            constant, linear = (power(polynomial[i], 2048) for i in (0, 2))
            trace = field_trace(mul(constant, power(linear, -2)))
            rows.append(dict(salt=official['salt'], batch=official['start'], shot=official['start']+lane,
                             selected_chart=chart, input_degree=len(source_locator)-1,
                             output_degree=len(output)-1, changed_wires=len(changes), delta_words=delta,
                             recurrence_coefficients=polynomial, squared_quadratic=[constant, linear, 1],
                             quadratic_irreducible=trace == 1))
    measure.json_write(args.output, dict(parent_sha256=source['original_sha256'], witnesses=rows))
    print(json.dumps([{k:v for k,v in row.items() if k != 'delta_words'} for row in rows]), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('diagnosis', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--parent', type=Path, default=PARENT_FILE)
    analyze(parser.parse_args())
