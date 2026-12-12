"""Reverse degree lower bound on the 926 traces. No feasibility claims."""
import sibling as R
from unique import trace
from screen import *
import io,contextlib,multiprocessing,os
def score(pair):
 i,p=pair
 U=trace(p);h=[U[k] for k in [14,16,18]]
 info={};b=screen(h,I,info)
 simple=b
 if b!=2.125:
  for j in (14,16,18):R.B[j]=U[j]
  stream=io.StringIO()
  with contextlib.redirect_stdout(stream):
   try:b=R.solve(I+[14,16,18],1.75)
   except AssertionError as e:
    if str(e)!='no path within budget':raise
    b='>1.75'
 return [i,info['dims'],simple,b]
if __name__=='__main__':
 a=json.loads(Path('paths.json').read_text());out=[]
 with multiprocessing.Pool(int(os.getenv('NUM_WORKERS','4')))as pool:
  for r in pool.imap(score,enumerate(a),chunksize=3):
   out.append(r)
   if len(out)%100==0:print(len(out),dict(Counter(p[3] for p in out)),flush=True)
 print('preliminary',dict(Counter(r[2]for r in out)))
 print('combined',dict(Counter(r[3]for r in out)))
 print('at or below 1.75',sum(isinstance(r[3],float)and r[3]<=1.75 for r in out))
 Path('frontier.json').write_text(json.dumps(out)+'\n')
