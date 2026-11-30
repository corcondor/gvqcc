from pathlib import Path
import mmap,struct,sys,shutil,hashlib
parent=Path(sys.argv[1]);out=Path(sys.argv[2]);plan=Path(sys.argv[3]);want='3013ccfa1ab2ffdccd5493dd3f65afaede3a530225a4112d62435c70f8dfbd37'
with parent.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==want
shutil.copyfile(parent,out)
n=0
with out.open('r+b') as f, mmap.mmap(f.fileno(),0) as m:
 for line in plan.read_text().splitlines():
  t,a,b=line.split()
  if t=='patch':struct.pack_into('<I',m,int(a),int(b));n+=1
 m.flush()
assert n==169805
with out.open('rb') as f:print(hashlib.file_digest(f,'sha256').hexdigest(),out,flush=True)
