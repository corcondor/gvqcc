"""Run the original reference verifier with a Windows spawn / checkpoint scheduler.
No gate, seed, test, score or shot formula is patched. Only the dispatch of independent chunks changes.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["MKL_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import sys,time,hashlib,json,multiprocessing as mp
from pathlib import Path
import kickmix as km
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def dispatch(tri):
    func,tasks,workers=tri
    global worker
    worker=func
    class Ready(Exception):pass
def initialize(circuit,salt,batch,shots,verifier):
    global worker
    if os.name=='nt':
        import ctypes
        ctypes.windll.kernel32.SetPriorityClass(ctypes.c_void_p(-1),0x00004000)
    sys.path.insert(0,verifier)
    import verify_submission_invsqrt as official
    class Ready(Exception):pass
    def install(fn,tasks,n):
        global worker
        worker=fn
        raise Ready
    official._run_parallel=install
    try:official.verify(km.Circuit.from_file(circuit),official.ProblemSpecInvSqrt.for_n_p(10,shots_per_x=shots),salt=salt,batch_size=batch)
    except Ready:pass
    else:raise AssertionError('worker initialization')
def work(task):return task,worker(task)
def main():
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('kmb')
    parser.add_argument('verifier_dir')
    parser.add_argument('--workers',default=4,type=int)
    parser.add_argument('--shots',default=64,type=int)
    parser.add_argument('--batch',default=5376,type=int)
    parser.add_argument('--salts',nargs='+',default=['default','notebook'])
    args=parser.parse_args()
    kmb=Path(args.kmb).resolve()
    verifier=str(Path(args.verifier_dir).resolve())
    sys.path.insert(0,verifier)
    import verify_submission_invsqrt as official
    vhash=sha(official.__file__)
    assert vhash=='ddef520dec6b68d1cf0a6f328ddd36d79eb84570b9192cf3f7acaf073f06733a'
    circ=km.Circuit.from_file(str(kmb))
    digest=sha(kmb)
    assert official._circuit_sha256(circ)==digest
    spec=official.ProblemSpecInvSqrt.for_n_p(10,shots_per_x=args.shots)
    out=Path('receipts_'+digest[:12])
    out.mkdir(exist_ok=True)
    for name in args.salts:
        salt='' if name=='default' else name
        def launch(fn,tasks,max_workers):
            mark=dict(circuit=digest,verifier=vhash,salt=salt,batch=args.batch,shots=args.shots,max_x=spec.max_x)
            ckpt=out/f'{name}-{args.shots}-chunks.jsonl'
            done={}
            if ckpt.is_file():
                lines=ckpt.read_text().splitlines()
                assert json.loads(lines[0])==mark
                for row in lines[1:]:
                    a,b=json.loads(row)
                    b[1]=tuple(b[1]);done[tuple(a)]=tuple(b)
            else:ckpt.write_text(json.dumps(mark)+'\n')
            # Independently cross-check the first result in-process in every run.
            ref=fn(tasks[0])
            pending=[t for t in tasks if t not in done]
            print(name,digest,'chunks',len(tasks),'pending',len(pending),'official reference',ref,flush=True)
            if pending:
                st=time.perf_counter()
                with mp.get_context('spawn').Pool(args.workers,initializer=initialize,initargs=(str(kmb),salt,args.batch,args.shots,verifier))as pool,ckpt.open('a')as f:
                    for j,(key,value)in enumerate(pool.imap_unordered(work,pending,chunksize=1),1):
                        assert key not in done
                        done[key]=value
                        f.write(json.dumps((key,value))+'\n');f.flush()
                        if j%16==0 or j==1 or j==len(pending):
                            elapsed=time.perf_counter()-st
                            print(name,len(done),'/',len(tasks),'elapsed',round(elapsed,2),'ETA',round((len(pending)-j)*elapsed/j,2),flush=True)
            assert done[tasks[0]]==ref and set(done)==set(tasks)
            return [done[key]for key in tasks]
        official._run_parallel=launch
        res=official.verify(circ,spec,salt=salt,batch_size=args.batch)
        res.update(verifier_sha256=vhash,salt=name,batch_size=args.batch)
        (out/f'{name}{args.shots}.json').write_text(json.dumps(res,indent=2)+'\n')
        print('official',res,flush=True)
if __name__=='__main__':main()

