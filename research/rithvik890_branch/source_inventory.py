"""Inventory publicly released Rithvik DQI source, without compiling or submitting."""
import ast, hashlib, json, re, sys, zipfile
from pathlib import Path, PurePosixPath
p=Path(sys.argv[1])
PAT=re.compile(r'berlekamp|euclid|divstep|pade|locator|discrep|forney|syndrom|norm|inverse|inv_|_inv|middle|tensor|phase|pivot|residu|degree|alloc|free|mul|swap',re.I)
def digest(data):return hashlib.sha256(data).hexdigest()
def entries(p):
 if p.is_file():
  with zipfile.ZipFile(p) as z:
   for n in z.namelist():
    if not n.endswith('/'):
     q=PurePosixPath(n)
     if q.is_absolute() or '..' in q.parts:raise ValueError('unsafe path')
     if z.getinfo(n).file_size<20_000_000:yield n,z.read(n)
 else:
  for q in sorted(p.rglob('*')):
   if q.is_file() and q.stat().st_size<20_000_000:yield q.relative_to(p).as_posix(),q.read_bytes()
records=[]; manifests={};license_files=[];builds=[];syed=False
for n,b in entries(p):
 if 'dqi/' not in n and not n.startswith('dqi/'):
  if Path(n).name.upper() in ('LICENSE','NOTICE','LICENSE.TXT','NOTICE.TXT'):license_files.append(n)
  continue
 manifests[n]=digest(b)
 if Path(n).name.upper() in ('LICENSE','NOTICE','LICENSE.TXT','NOTICE.TXT'):license_files.append(n)
 if n.endswith('dqi/build.sh'):builds.append(n)
 if '/src/gen/syed/' in n:syed=True
 if Path(n).suffix not in ('.py','.cpp','.cc','.c','.hpp','.h','.rs','.sh'):continue
 s=b.decode('utf-8',errors='replace')
 loc=[]
 if n.endswith('.py'):
  try:
   for t in ast.walk(ast.parse(s)):
    if isinstance(t,(ast.FunctionDef,ast.AsyncFunctionDef)) and PAT.search(t.name):
     loc.append({'function':t.name,'line':t.lineno,'end':t.end_lineno,'calls':sorted({x.func.id if isinstance(x.func,ast.Name) else x.func.attr for x in ast.walk(t) if isinstance(x,ast.Call) and isinstance(x.func,(ast.Name,ast.Attribute))})})
  except SyntaxError:pass
 else:
  loc=[{'line':i,'text':l.strip()[:200]} for i,l in enumerate(s.splitlines(),1) if PAT.search(l) and '(' in l][:1000]
 if loc:records.append({'path':n,'sha256':digest(b),'locations':loc})
assert len(builds)==1 and syed and license_files,'unexpected or incomplete upstream dataset'
out={'dataset':'rithvikredrouthu/qcc-milestone-generators','target_kmb_sha256':'175a61e31f5ac33e2869c2d945caf194c12e1011a50588855e71546b16042099','source_archive_sha256':hashlib.file_digest(p.open('rb'),'sha256').hexdigest() if p.is_file() else None,'builds':builds,'license_files':license_files,'source_files':manifests,'functions':records,'exact_target_built':False,'official_score_claim':False}
Path(sys.argv[2]).write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps({'source_files':len(manifests),'function_files':len(records),'builds':builds,'exact_target_built':False}))

print("=== BUILD RECIPE AND GENERATOR MANIFESTS ===")
for n,b in entries(p):
 if n.endswith("dqi/build.sh") or ("dqi/" in n and Path(n).name in ("MANIFEST.json","README.md","README","NOTICE") and n.count("/")<=3):
  print("FILE",n,"SHA256",digest(b));print(b.decode("utf-8",errors="replace")[:20000])
print("=== GENERATOR SOURCE INDEX ===")
for n in manifests:
 if re.search(r'/src/gen/[^/]+\.(py|cpp|sh)$|/src/gen/(?:snap/gapb-simple-middle|syed)/[^/]+\.(py|cpp|sh)$|/src/[^/]+\.(py|cpp|sh)$',n):print(n)

# Selected files from the exact reconstruction path, not arbitrary unused alternatives.
print("=== SELECTED NATIVE BUILD AND ARITHMETIC PATH ===")
select={"dqi/src/gen/build_bounded.sh","dqi/src/gen/build_bounded.py","dqi/src/gen/production_j.py","dqi/src/s01/splice.py","dqi/src/s02/passes.sh","dqi/src/s06/build.py","dqi/src/s08/build.py","dqi/src/s14/head.py","dqi/src/s14/rebase.py","dqi/requirements.txt"}
for n,b in entries(p):
 if n in select:
  print("FILE",n,"SHA256",digest(b),"BYTES",len(b));print(b.decode("utf-8",errors="replace")[:13000])
 elif re.search(r'kickmix\.so$|verify_submission_dqi\.py$|requirements\.txt$|src/s0[68]/[^/]+$|src/kit/[^/]+$',n):print("PATH",n,"BYTES",len(b))
