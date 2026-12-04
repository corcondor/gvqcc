"""Regenerate both measured families from the pinned precision parent and one NPZ."""
from argparse import ArgumentParser
from pathlib import Path
import hashlib,json,shutil,tempfile
from zipfile import ZipFile
import numpy as np
from native_kmb import NativeKMB,Op
from verify_native_extended import parse,verify_family
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def rebuild(parent,control,destination,manifest):
    expected=json.loads(manifest.read_text())
    original=destination/'original';permuted=destination/'permuted'
    original.mkdir(parents=True,exist_ok=False);permuted.mkdir(exist_ok=False)
    shutil.copyfile(control,original/'submission.npz')
    with ZipFile(parent) as archive:
        if hashlib.sha256(archive.read('submission.npz')).hexdigest()!='9c40b7f01224fcc33550e311432eef8dbd474a8e4b929b7fdc269450ebedad3c':
            raise ValueError('precision parent SHA differs')
        for k in range(15):
            name=f'angle_k_{k}.kmb';path=original/name
            path.write_bytes(archive.read(name));c=NativeKMB.read(path)
            addr=parse(path)['registers']['selection'];gate=Op(33,(addr[4],addr[0]))
            c.ops=[gate]+c.ops+[gate];(permuted/name).write_bytes(c.to_bytes())
    z=dict(np.load(control));ids=np.arange(1219);pi=ids^((ids>>4)&1)
    group=np.where(ids<76,-1,(ids-76)//127)
    np.testing.assert_array_equal(pi[pi],ids);np.testing.assert_array_equal(group[pi],group)
    z['angle_words']=z['angle_words'][pi];q=pi[76:]-76
    for field in ('W','U'):
        v=z[field];z[field]=v.reshape(1143,-1)[q].reshape(v.shape)
    np.savez_compressed(permuted/'submission.npz',**z)
    for key,fam in [('original',original),('permuted',permuted)]:
        for name,hashval in expected[key].items():
            if sha(fam/name)!=hashval:raise ValueError((key,name,'hash differs'))
        check=verify_family(fam)
        assert check['pass_all'] and check['paid_toffoli_per_pass']==3225 and check['qubits']==128
        print(key, 'all 16 SHA256 digests match;',check['transitions'],'transitions;',check['phase_address_checks'],'phase-address coefficients;',check['instructions_per_pass'],'instructions')
if __name__=='__main__':
    ap=ArgumentParser()
    for n in ('parent','control','destination','manifest'):ap.add_argument(n,type=Path)
    x=ap.parse_args();rebuild(x.parent,x.control,x.destination,x.manifest)
