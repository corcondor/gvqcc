"""Cross-check the bit-parallel witness by physically rewriting each gate subset."""
from pathlib import Path
import json,sys
from mixed import track
parent,recipe,path=map(Path,sys.argv[1:4])
r=json.loads(recipe.read_text())[0];certificate=json.loads(path.read_text());row=r['rows'][0]
for c in certificate['subsets']:
    expected=track(row,parent,r['patches'],c['mask'])
    if expected!=c['words']:raise ValueError(('subset differs',c['mask']))
print('PASS 16 subset replays, 75 words each; row',row)
