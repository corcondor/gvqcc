"""Reconstruct the two requested cost.py splices from the proved loan, not the old tape."""
import contextlib, io, re, json, textwrap
from pathlib import Path
import kickmix
from expected import count
body=Path('loan17.py').read_text()
body=body[:body.index('# Independently validate')]
body=body.replace('assert len(done)==17', 'assert len(done)==len(repeats)')
body=body.replace("key='b'+str(max(map(int,re.findall(r'\\bb(\\d+)\\b',' '.join(rows))))+1)", "key='b2780';assert not re.search(r'\\bb2780\\b',' '.join(rows))")
assert "key='b2780'" in body
parent='compact36.kmb'
raw=str(kickmix.Circuit.from_file(parent)).splitlines()
control=count(parent)
keys=('mean_paid','ccx','ccz','mean_hmr')
res=[]
for stop in [9235,11034]:
 script=body.replace('START,STOP=8735,11034',f'START,STOP=8804,{stop}')
 script=script.replace('def finds(i):', 'repeats=[i for i in repeats if i<STOP]\ndef finds(i):')
 V={}
 with contextlib.redirect_stdout(io.StringIO()):exec(compile(script,'loan17_replay_8804.py','exec'),V)
 assert V['key']=='b2780'
 ops=V['edit']; name=f'diagnostic_8804_{stop}.kmb'
 edited=raw[:23+8804]+ops+raw[23+stop:]
 kickmix.Circuit('\n'.join(edited)+'\n').to_file(name,format='kmb')
 assert str(kickmix.Circuit.from_file(name)).splitlines()==edited
 result=count(name)
 row={'start_0_based':8804,'stop_0_based':stop,'gross_delta':{k:control[k]-result[k] for k in keys},'before_restore_paid':result['mean_paid'],'all_inputs':3133452,'all_histories_at_splice':True,'complete_circuit':False,'missing':'restore old q9 and cancel b2780 * old q9'}
 res.append(row);print(row,flush=True)
Path('cost_8804_replay.json').write_text(json.dumps(res,indent=2)+'\n')
