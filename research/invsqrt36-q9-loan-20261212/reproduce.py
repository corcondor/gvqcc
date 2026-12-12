"""Regenerate the connected trial and exact receipts from the pinned parent."""
from argparse import ArgumentParser
from hashlib import sha256
import os
from pathlib import Path
import subprocess
import sys

import numpy as np

HERE=Path(__file__).resolve().parent
PARENT_DIR=HERE.parent/"invsqrt36-cross-boundary-20261212"
sys.path.insert(0,str(PARENT_DIR))

from build_joint import extract_words
from common import tape
from loan13 import SHA
from rational_chart import COARSE


def charts(words,out):
    for n,groups in ((8,(4,4)),(9,(4,4)),(10,(3,3,2)),(10,(4,4)),(10,(3,3,3)),(10,(4,3,3))):
        qs=COARSE[:n]
        mask=sum(1<<q for q in [9,*qs])
        support=np.unique(words&mask)
        contents=[" ".join(map(str,[n,len(support),len(groups),*groups]))]
        for word in map(int,support):
            id_=sum((word>>q&1)<<j for j,q in enumerate(qs))
            contents.append(f"{id_} {word>>9&1}")
        runs="".join(map(str,groups))
        (out/f"chart{n}_{runs}.txt").write_text("\n".join(contents)+"\n",encoding="utf-8",newline="\n")


def main():
    cli=ArgumentParser(description=__doc__)
    cli.add_argument("--parent",type=Path,default=PARENT_DIR/"csa_selector36.kmb")
    cli.add_argument("--out",type=Path,required=True)
    cli.add_argument("--extended",action="store_true")
    args=cli.parse_args()
    parent=args.parent.resolve()
    out=args.out.resolve()
    out.mkdir(parents=True,exist_ok=True)
    env=os.environ.copy()
    env["PYTHONPATH"]=str(PARENT_DIR)
    env["OPENBLAS_NUM_THREADS"]="1"
    env["OMP_NUM_THREADS"]="1"
    def run(script, *params):
        subprocess.run([sys.executable,str(HERE/script),*map(str,params)],env=env,check=True)
    run("loan13.py",parent,out)
    run("build_joint.py",parent,out)
    run("boundary_certificate.py",parent,out/"boundary_certificate.json")
    run("quartic_certificate.py",parent,out/"quartic_certificate.json")
    kmb=out/"q9_joint36.kmb"
    archived=HERE/"q9_joint36.kmb"
    assert sha256(kmb.read_bytes()).digest()==sha256(archived.read_bytes()).digest()
    run("native_local.py",parent,kmb,out/"native_local.json")
    if args.extended:
        _,rows=tape(parent,SHA)
        w=extract_words(rows)
        data=out/"pair11034.npy"
        np.save(data,w)
        charts(w,out)
        run("rational_chart.py",data,"--full-degree-three")
        run("chart_support.py",data,"--cap",8)
        run("joint_screen.py",parent,out/"joint_screen.json")
        run("degree_temporal.py",parent,out/"degree_temporal.json")
        run("dirty_chart.py",parent,out/"dirty_chart.json")


if __name__=="__main__":
    main()
