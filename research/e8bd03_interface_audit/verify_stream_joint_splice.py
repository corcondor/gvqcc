"""Native differential checks for the bounded-memory whole-tape splice writer."""
import hashlib
import io
import json
from pathlib import Path
import tempfile
import numpy as np
import kickmix as km
import zstandard as zstd
from sparse_guard import serialize
from stream_joint_splice import splice,columns,load_program

ROOT=Path(__file__).resolve().parent

def gate(op,*q,bit=0,cond=0):return (op,(*q,0,0,0)[0],(*q,0,0,0)[1],(*q,0,0,0)[2],bit,cond)

def patch(name,start,end,gates,bits=20):
    return dict(name=name,start=start,end=end,bits=bits,gates=gates,new=columns(gates),old={})

def main():
    ops=[gate(17,899),gate(17,899),gate(66,bit=19),gate(66,bit=19),
         gate(49,0,1,5),gate(49,0,1,5),gate(18,20),gate(80,7,bit=4),
         gate(144,6,cond=4),gate(129,cond=0),gate(33,2,4),gate(33,2,4),gate(1),
         gate(146,3,cond=7),gate(194,bit=2,cond=5)]
    original=serialize([(op,tuple((a,b,t)[:(op&48)>>4]),bit,cond) for op,a,b,t,bit,cond in ops],900,20)
    sha=hashlib.sha256(original).hexdigest();rows=[]
    rng=np.random.default_rng(20261129);q0=rng.integers(0,2,(900,128),dtype=np.uint8).astype(bool)
    b0=rng.integers(0,2,(20,128),dtype=np.uint8).astype(bool)
    qs=km.array([km.q(i) for i in range(900)]);bs=km.array([km.b(i) for i in range(20)])
    before=km.Circuit.from_file(io.BytesIO(original),format='kmb')
    with tempfile.TemporaryDirectory() as td:
        td=Path(td)
        for compressed in (False,True):
            src=td/('input.zst' if compressed else 'input.kmb')
            src.write_bytes(zstd.ZstdCompressor().compress(original) if compressed else original)
            out=td/('output.kmb' if compressed else 'output.zst')
            program=td/'classical.kmb'
            program_raw=serialize([(66,(),19,0),(66,(),19,0)],0,20)
            program.write_bytes(program_raw)
            inserted=load_program(program,7,hashlib.sha256(program_raw).hexdigest())
            result=splice(src,out,[patch('cancel-CCX',4,6,[]),inserted,patch('cancel-CX',10,12,[])],sha)
            raw=out.read_bytes()
            if str(out).endswith('.zst'):
                with zstd.ZstdDecompressor().stream_reader(io.BytesIO(raw)) as f:raw=f.read()
            assert hashlib.sha256(raw).hexdigest()==result['output_raw_sha256']
            after=km.Circuit.from_file(io.BytesIO(raw),format='kmb')
            assert int(before.operation_statistics().num_toffoli_like)-int(after.operation_statistics().num_toffoli_like)==2
            assert result['before_ccx']-result['after_ccx']==2
            for seed in (17,391,997,20261129):
                snapshots=[]
                for c in (before,after):
                    s=km.Simulator(batch_size=128,seed=seed,counting_operations=True)
                    s.use_same_registers_as(c);s.write_across_shots(qs,q0);s.write_across_shots(bs,b0);s.do(c)
                    snapshots.append((s.read_across_shots(qs),s.read_across_shots(bs),s.read_phase_flipped_across_shots()))
                assert all(np.array_equal(a,b) for a,b in zip(*snapshots))
            rows.append(dict(compressed_input=compressed,shots=128,seeds=4,errors=0,**result))
        try:splice(src,td/'bad-history.zst',[patch('deleted-reset',6,7,[])],sha)
        except ValueError as e:assert 'RESET/HMR' in str(e)
        else:raise AssertionError('deleted RESET accepted')
        assert not (td/'bad-history.zst').exists() and not (td/'bad-history.zst.partial').exists()
        try:splice(src,td/'wrong-input.zst',[patch('cancel',4,6,[])],'0'*64)
        except AssertionError:pass
        else:raise AssertionError('wrong baseline accepted')
        assert not (td/'wrong-input.zst').exists()
    receipt=dict(scope='Synthetic splice-writer tests; no full Hybrid12 candidate generated',
                 rows=rows,deleted_reset_rejected=True,wrong_baseline_rejected=True)
    (ROOT/'stream_splice_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(receipt,indent=2))

if __name__=='__main__':main()
