"""Byte-level replay or patch application using the verified 3142 package."""
from pathlib import Path
import argparse, hashlib, json, shutil, subprocess, sys
HERE=Path(__file__).resolve().parent
M=json.loads((HERE/'manifest26.json').read_text())

def verify(p,d):
    for n,w in d.items():
        if hashlib.sha256((p/n).read_bytes()).hexdigest()!=w:
            raise ValueError(f'SHA mismatch: {p/n}')

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('parent',type=Path,help='original 3142 dfthcsos folder')
    parser.add_argument('out',type=Path,help='fresh output root')
    parser.add_argument('--patch',type=Path,help='folder containing all ten modified .kmb files')
    a=parser.parse_args()
    verify(a.parent,M['parent'])
    target=a.out/'dfthcsos'
    if target.exists():
        raise FileExistsError(target)
    if a.patch:
        verify(a.patch,{n:M['child'][n]for n in M['changed']})
        target.mkdir(parents=True)
        for n in M['child']:
            origin=a.patch if n in M['changed'] else a.parent
            shutil.copyfile(origin/n,target/n)
    else:
        subprocess.run([sys.executable,str(HERE/'order26.py'),str(a.parent),str(a.out)],check=True)
    verify(target,M['child'])
    print('PASS verified 16 parent hashes, 16 child hashes and ten changed banks')
if __name__=='__main__':
    main()
