"""Prepare ANGLE28 using the GitHub source and the two authorized data archives."""
import argparse, hashlib, json, os, shutil, subprocess, sys, tarfile, zipfile
from pathlib import Path
HERE=Path(__file__).resolve().parent
BASE="e615a362a7b8385413ff93011f84c9df7bf1165db970d568c4d81e5d1733d4da"
def h(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def run(*args,cwd=None):
    subprocess.run([sys.executable,*map(str,args)],cwd=cwd,check=True)
def put(p,x):p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(x)
def main():
    if not __debug__: raise RuntimeError("Enable assertions")
    p=argparse.ArgumentParser()
    p.add_argument("braid_zip",type=Path)
    p.add_argument("angle27_delta",type=Path,help="Only its coefficient patch bytes are read")
    p.add_argument("out",type=Path)
    o=p.parse_args()
    base,delta,w=[x.resolve() for x in (o.braid_zip,o.angle27_delta,o.out)]
    if h(base)!=BASE:raise ValueError("wrong Braid26 base")
    os.environ.update(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1")
    os.environ.pop("PYTHONOPTIMIZE",None)
    w.mkdir()
    for d in ["basis","graph","coeff"]:shutil.copytree(HERE/d,w/d)
    with tarfile.open(delta) as t:
        put(w/"coeff/coeff.patch.xz",t.extractfile("Delta27/coeff/coeff.patch.xz").read())
    with zipfile.ZipFile(base) as z:
        for n in [f"angle_k_{i}.kmb" for i in range(15)]+["submission.npz"]:
            put(w/"ParentChanges"/n,z.read("chem/dfthcsos/"+n))
        for n in ["compare.py","exact.py","validate.sh","reference.u8"]:
            put(w/"audit"/n,z.read("chem/verify/"+n))
    shutil.copytree(w/"ParentChanges",w/"Main3142",ignore=shutil.ignore_patterns("*.npz"))
    run(w/"coeff/apply.py",w/"ParentChanges/submission.npz",w/"Main3142/submission.npz")
    run(w/"coeff/pin.py",w/"ParentChanges/submission.npz",w/"Main3142/submission.npz",w/"audit",w/"pinned")
    for d in ["basis","graph"]:shutil.copytree(w/"ParentChanges",w/d/"parent")
    expect=json.loads((HERE/"graph-output-sha256.json").read_text())
    for k in [0,1,5,7,11]:
        n=f"angle_k_{k}.kmb";d=f"tg{k}"
        run("tetra.py","parent/"+n,d,k,12,cwd=w/"graph")
        out=w/"graph"/d/n
        assert h(out)==expect[d],f"rebuild hash mismatch for bank {k}"
        shutil.copy2(out,w/"Main3142"/n)
    print("PASS: ANGLE28 input prepared; five rewritten bank hashes match")
if __name__=="__main__":main()
