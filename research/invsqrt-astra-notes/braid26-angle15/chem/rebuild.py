"""Rebuild all 15 ANGLE banks from the validated 3142 input, and verify byte identity."""
from pathlib import Path
import tempfile,subprocess,shutil,hashlib,sys,json
H=Path(__file__).resolve().parent
sys.path[:0]=[str(H/'core')]
from check26 import M,verify
if not __debug__:raise RuntimeError('assertions required')
src=Path(sys.argv[1]).resolve();dst=Path(sys.argv[2]).resolve()
if dst.exists():raise FileExistsError(dst)
verify(src,M['parent'])
subprocess.run([sys.executable,str(H/'core/check26.py'),str(src),str(dst)],check=True)
with tempfile.TemporaryDirectory()as wd:
 p=Path(wd)
 shutil.copytree(src,p/'parent')
 subprocess.run([sys.executable,str(H/'rest/pf.py'),'0','1','5','7','11'],cwd=wd,check=True)
 for f in (p/'compiled').glob('*.kmb'):shutil.copyfile(f,dst/'dfthcsos'/f.name)
goal=json.loads((H/'final-sha256.json').read_text())
verify(dst/'dfthcsos',goal)
print('PASS: 15 regenerated ANGLE banks and NPZ match all published SHA-256 values.')
