"""Run the hash-checked Native regression using an ordinary installed KickMix 1.0.0 wheel."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('circuit',type=Path);p.add_argument('sha');p.add_argument('output',type=Path);p.add_argument('--scratch',type=Path);p.add_argument('--both-salts',action='store_true');p.add_argument('--workers',type=int,default=1)
    args=p.parse_args();base=Path(__file__).resolve().parent;runtime=base/'runtime'
    dest=args.output.resolve();dest.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=args.scratch) as dirname:
        temp=Path(dirname);indexed=temp/'circuit.zst';idx=temp/'circuit.idx';so=temp/'read.so'
        subprocess.run([sys.executable,runtime/'index_kmb.py',args.circuit.resolve(),indexed,idx,args.sha],check=True)
        subprocess.run(['cc','-shared','-fPIC','-O2','-DGVQ_USE_ZSTD',runtime/'indexed_pages.c','-ldl','-lzstd','-o',so],check=True)
        env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MALLOC_ARENA_MAX='1',GVQ_COMPACT_BITS='1',GVQ_INDEXED_TAPE=str(indexed),GVQ_NATIVE_INDEX=str(idx),LD_PRELOAD=str(so),PYTHONPATH=os.pathsep.join([str(runtime),os.environ.get('PYTHONPATH','')]))
        runner=runtime/'official_native.py' if args.both_salts else base/'replay.py'
        cmd=[sys.executable,'-B',runtime/'compressed_load.py',runner,indexed,runtime/'verify_submission_dqi.py',dest,'--expected-sha',args.sha,'--workers',str(args.workers)]
        subprocess.run(cmd,env=env,check=True)
        if args.both_salts:
            audit=runtime/'verify_official_receipts.py';expected=dest/'expected-inputs.json'
            subprocess.run([sys.executable,audit,'inputs',args.sha,expected],check=True,env=env)
            subprocess.run([sys.executable,audit,'audit',dest,expected,dest/'verified.json'],check=True,env=env)
if __name__=='__main__':
    main()
