"""Generate the 94-product witnesses in a fresh directory using the stored dual selections."""
import os, shutil, sys, subprocess, json
from pathlib import Path
d=Path(__file__).resolve().parent
out=Path(sys.argv[1]).resolve()
out.mkdir(parents=True,exist_ok=False)
for p in ['build.py','pre.py','mat.py','scank.py','faster.py','tail.py','final.py','match.cpp']:
    shutil.copy(d/p,out/p)
s=(out/'pre.py').read_text().replace("S.parent/'analysis/translate.json'","S/'translate.json'")
(out/'pre.py').write_text(s)
shutil.copy(d.parent/'analysis/translate.json',out/'translate.json')
os.environ.update(PYTHONPATH=str(d.parent/'solver'),ANGLE_PARENT=str(Path(os.environ['ANGLE_PARENT']).resolve()))
subprocess.run(['g++','-std=c++17','-O3','match.cpp','-o','match'],cwd=out,check=True)
for k in ('1','5','7','11'):
    target=json.loads((d/f'fold{k}.json').read_text())
    (out/f'{k}.out').write_text(target['dual']+'\n')
    for f in ['build','tail','final']:
        if f=='final':
            with (out/f'{k}.in8').open() as src,(out/f'{k}.ans').open('w') as dst:
                subprocess.run(['./match'],cwd=out,stdin=src,stdout=dst,check=True)
        subprocess.run([sys.executable,f+'.py',k],cwd=out,check=True)
    new=json.loads((out/f'fold{k}.json').read_text())
    print(k,'full rows verified; same witness',new==target,flush=True)
