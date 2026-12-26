"""Rebuild an ANGLE bundle from PR 697 and the recorded controls."""
import argparse
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / 'chemistry-3113-128q-dualflag-domino-20261223' / 'Chemistry_3113_128Q_verified_dfthcsos.zip'
EXPECTED = '199b49e3b33afa38558123816372430b35c7879ec3a54f3b55994697d55f8600'
FILES = sorted([f'angle_k_{k}.kmb' for k in range(15)]+['submission.npz'])
BANKS = [1,5,7,11]


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def archive(folder, target):
    with ZipFile(target, 'x') as z:
        for name in FILES:
            info = ZipInfo(name, (2026,12,23,0,0,0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            z.writestr(info, (folder/name).read_bytes(), ZIP_DEFLATED, compresslevel=9)


def extract(parent, folder):
    if sha(parent) != EXPECTED:
        raise ValueError('PR 697 archive hash mismatch')
    folder.mkdir()
    with ZipFile(parent) as z:
        for name in FILES:
            (folder/name).write_bytes(z.read(name))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--parent', type=Path, default=PARENT)
    parser.add_argument('--out', type=Path, default=HERE/'rebuilt')
    parser.add_argument('--audit-only', action='store_true')
    args = parser.parse_args()
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1')
    env.pop('PYTHONOPTIMIZE', None)
    def run(script,*paths):
        subprocess.run([sys.executable,'-B',HERE/'dual'/script,*paths],env=env,check=True)
    with TemporaryDirectory() as temp:
        build = Path(temp)/'dfthcsos'
        extract(args.parent, build)
        env['ANGLE_PARENT']=str(build)
        certs = {k:HERE/'certificates'/f'bank{k}.json' for k in BANKS}
        run('audit.py',*certs.values())
        if args.audit_only:
            return
        if args.out.exists() or args.out.with_suffix('.zip').exists():
            raise FileExistsError('choose a new --out folder and zip name')
        for k,cert in certs.items():
            if 'sha256' not in json.loads(cert.read_text()):
                raise ValueError(f'missing emission certificate for bank {k}')
            run('emit.py',str(k),cert,build/f'angle_k_{k}.kmb')
        run('rebuild.py',build)
        proof = HERE/'proof'/'circuits.sha256'
        matches = {name:sha(build/name) for name in FILES}
        if proof.exists():
            expected = {name:h for h,name in (line.split() for line in proof.read_text().splitlines())}
            if expected != matches:
                raise ValueError('bytewise mismatch with verified circuits')
        args.out.mkdir(parents=True)
        for name in FILES:
            (args.out/name).write_bytes((build/name).read_bytes())
        archive(args.out,args.out.with_suffix('.zip'))
        print('Verified 16 files in',args.out)
        print('Archive SHA-256',sha(args.out.with_suffix('.zip')))


if __name__=='__main__':
    main()
