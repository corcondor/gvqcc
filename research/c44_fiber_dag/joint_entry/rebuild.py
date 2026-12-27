"""Rebuild an archived joint-entry KMB family from the pinned precision parent."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import tempfile
from zipfile import ZipFile
import numpy as np

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'src'))
from native_kmb import NativeKMB
from verify_native_extended import parse, targets, verify_family
from repair_cache import repair, rewrite

def extract_member(archive,name,path):
    (path/name).write_bytes(archive.read(name))

def rebuild(parent,archive,destination):
    destination.mkdir(parents=True,exist_ok=False)
    names=[f'angle_k_{i}.kmb' for i in range(15)]
    with tempfile.TemporaryDirectory() as tmp, ZipFile(parent) as base, ZipFile(archive) as target:
        source=Path(tmp)
        extract_member(base,'submission.npz',source)
        digest=hashlib.sha256((source/'submission.npz').read_bytes()).hexdigest()
        if digest!='9c40b7f01224fcc33550e311432eef8dbd474a8e4b929b7fdc269450ebedad3c':
            raise ValueError('source is not the precision parent')
        extract_member(target,'submission.npz',destination)
        triple='triple.json' in target.namelist()
        record=json.loads(target.read('triple.json' if triple else 'recipe.json'))
        parts=record.get('sites',record.get('patches',[record]))
        with np.load(source/'submission.npz') as z:words=z['angle_words'].copy()
        words[record['rows']]=record['words']
        with np.load(destination/'submission.npz') as z:np.testing.assert_array_equal(words,z['angle_words'])
        ends=targets(words)
        for bank,name in enumerate(names):
            extract_member(base,name,source)
            circuit=NativeKMB.read(source/name)
            for part in sorted((p for p in parts if p['bank']==bank),key=lambda p:-p['index']):
                rewrite(circuit,part)
            if not triple:
                circuit,receipt=repair(circuit,parse(source/name),ends[bank],ends[bank+1],len(words))
                if circuit is None:raise ValueError(f'phase repair failed at bank {bank}: {receipt}')
            data=circuit.to_bytes()
            if data!=target.read(name):raise ValueError(f'rebuilt {name} differs from the measured binary')
            (destination/name).write_bytes(data)
    check=verify_family(destination)
    if not check['pass_all'] or check['paid_toffoli_per_pass']!=3225:
        raise ValueError('independent full-family interpretation failed')
    print(f'{archive.name}: 15 matching binaries, 3225 paid/pass, exact checks passed')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ('parent','archive','destination'):p.add_argument(arg,type=Path)
    a=p.parse_args();rebuild(a.parent,a.archive,a.destination)
