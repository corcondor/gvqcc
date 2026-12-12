from screen import *
from unique import trace
import sibling as R
from contextlib import redirect_stdout
from io import StringIO
ps=json.loads(Path('paths.json').read_text())
z=json.loads(Path('matches.json').read_text())
def probe(U):
 for k in (14,16,18):R.B[k]=U[k]
 log=StringIO()
 with redirect_stdout(log):
  try:b=R.solve(I+[14,16,18],2)
  except AssertionError as e:b='>2' if str(e)=='no path within budget' else '?'
 return b,log.getvalue()
for i in z:
 U=trace(ps[int(i)])
 print(i,*probe(U),flush=True)
