from pathlib import Path
import sys,hashlib,json,shutil,zipfile
import numpy as np
def extract(zipname,target):
 z=zipfile.ZipFile(zipname)
 assert hashlib.sha256(Path(zipname).read_bytes()).hexdigest()=='23ae8489d3fb716dd7479f13bd4b4eeeb216ef62be84a4380c5cdeba5546b3a5'
 expected=['angle_k_%d.kmb'%i for i in range(15)]+['submission.npz']
 assert len(z.namelist())==len(expected) and set(z.namelist())==set(expected)
 d=Path(target)
 d.mkdir(exist_ok=False)
 for i in expected:(d/i).write_bytes(z.read(i))
 with np.load(d/'submission.npz',allow_pickle=False) as data:
  for name in data.files:print(name,data[name].shape,data[name].dtype)
  print(hashlib.sha256(data['angle_words'].astype('uint8').tobytes()).hexdigest())
if __name__=='__main__':extract(*sys.argv[1:])
