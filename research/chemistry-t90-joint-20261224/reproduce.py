"""Rebuild the five modified banks and check the submission and separate H129 plans."""
import argparse
from pathlib import Path
import os, json, sys, tempfile, subprocess, zipfile

HERE = Path(__file__).resolve().parent
SOLVER = HERE / 'solver'
FILES = ['submission.npz'] + [f'angle_k_{b}.kmb' for b in range(15)]

def read(path):
    return json.loads(path.read_text(encoding='utf-8'))

def work():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('output', type=Path, help='New directory to hold the 16 submission files')
    ap.add_argument('--source', type=Path, default=HERE.parent/'chemistry-h130-128q-3064-20261224')
    ap.add_argument('--official', type=Path, help='Path to dfthcsos/verify.py to rerun both salts')
    ap.add_argument('--intermediate', action='store_true',help='Recreate the earlier 3063.5 test instead of the accepted 3063 circuit')
    args = ap.parse_args()
    accepted = HERE/'accepted'
    results = (HERE if args.intermediate else accepted)/'results'
    archive = HERE/'submission_3063p5_128q.zip' if args.intermediate else accepted/'submission_3063_128q.zip'
    out = args.output.resolve()
    source = args.source.resolve()
    out.mkdir(parents=True,exist_ok=False)
    with zipfile.ZipFile(source/'submission_3064_128q_h130.zip') as z:
        for f in FILES:
            (out/f).write_bytes(z.read(f))
    os.environ.update(ANGLE_PARENT=str(out), PYTHONPATH=str(SOLVER),
                      OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    sys.path.insert(0,str(SOLVER))
    from inner import rank, apply
    from exact import digest, PARENT
    assert digest(out)==PARENT
    def run(*cmd):
        subprocess.run([sys.executable,*map(str,cmd)],check=True)
    def check_json(path,*cmd):
        data = json.loads(subprocess.check_output([sys.executable,*map(str,cmd)]))
        assert data==read(path), path
        print('Matched',path.name,flush=True)
    run(SOLVER/'audit_bank0.py')
    with tempfile.TemporaryDirectory() as tmp:
        for key,plan in read(SOLVER/'layers.json').items():
            bank=int(key)
            if not bank and not args.intermediate:
                run(accepted/'audit_bank0.py')
                run(accepted/'bank0.py',accepted/'bank0_replay.json',out/'angle_k_0.kmb')
                continue
            original=(source/'certs'/f'angle_k_{bank}_h130_replay.json'
                      if bank else SOLVER/'bank0_replay.json')
            d=read(original)
            n=plan['n']
            U=d['U81_199']
            V=U[:n]
            g=d['U144_gates'][:n-14]
            for a,b in plan['controls']:
                assert 0<a<1<<n and 0<b<1<<n
                v=apply(V,a)&apply(V,b)
                V.append(v)
                g.append([a,b,v])
            assert rank(V)==len(V)==len(U)==rank(U+V)
            d['U81_199']=V
            d['U144_gates']=g
            cert=Path(tmp)/f'b{bank}.json'
            cert.write_text(json.dumps(d),encoding='utf-8')
            target=out/f'angle_k_{bank}.kmb'
            if bank:
                run(SOLVER/'h130.py',bank,cert,target)
            else:
                run(SOLVER/'bank0.py',cert,target)
    with zipfile.ZipFile(archive) as z:
        assert sorted(z.namelist())==sorted(FILES)
        for f in FILES:
            assert z.read(f)==(out/f).read_bytes(), f
    check_json(results/'exact.json',SOLVER/'exact.py',out)
    if not args.intermediate:
        check_json(results/'paid.json',accepted/'paid.py',out)
    for b in (1,5,7,11):
        run(HERE/'plans'/'check.py',b)
    check_json(HERE/'analysis'/'rectangle.json',HERE/'analysis'/'rectangle.py',source/'certs')
    check_json(HERE/'analysis'/'joint'/'shared.json',HERE/'analysis'/'joint'/'shared.py')
    check_json(HERE/'analysis'/'tail_phase.json',HERE/'analysis'/'tail_phase.py')
    check_json(HERE/"analysis"/"order_bound.json",HERE/"analysis"/"order_bound.py")
    if args.official:
        for name,extra in [('default',[]),('notebook',['--salt','notebook-verification'])]:
            check_json(results/f'{name}_64.json',args.official,out,'--shots-per-address',64,*extra)
    print('PASS',digest(out))
if __name__=='__main__':
    work()
