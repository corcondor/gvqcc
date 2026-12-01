import zipfile, sys, hashlib, re
from pathlib import Path
p=Path(sys.argv[1])
with zipfile.ZipFile(p) as z:
 print("SOURCE ZIP",hashlib.sha256(p.read_bytes()).hexdigest())
 for n in z.namelist():
  if n.startswith('dqi/') and (n.endswith(('/pp4cache.py','/nativecells.py','/run_passes.sh','/exp/mul99/kernels.py','/prepass/prepass.py')) or n in ['dqi/src/s09/outer.py','dqi/src/s14/head.py']):
   b=z.read(n)
   if ('/s06/' in n or '/s08/' in n or n.endswith(('/run_passes.sh','/nativecells.py')) or '/src/kit/' in n or n.endswith('/s09/outer.py')):
    print("==== FILE",n,len(b),hashlib.sha256(b).hexdigest())
    print(b.decode(errors='replace')[:16000])
 print('==== FIELD SOURCES')
 for n in z.namelist():
  if n.startswith('dqi/src/kit/') and (n.endswith('/field.py') or '/mul99/' in n or '/prepass/' in n):print(n)
