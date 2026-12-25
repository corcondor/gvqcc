"""Allow one previously formed mixed control of rectangle rank at most two."""
from pathlib import Path
import sys,json
sys.path.insert(0,'flex')
import first,heavy
def check(src):
 p=Path(heavy.__file__)
 code=p.read_text()
 marker="(Path(__file__).resolve().parent.parent/'base'/f'certs/optimized{k}.json')"
 assert code.count(marker)==1
 code=code.replace(marker,"source")
 env={'__name__':'bank0check','source':Path(src)}
 exec(compile(code,'audit_new_bank0','exec'),env)
 first.data=env['data']
 import filter
 C=first.setup(0);O,n=C
 S=first.listall(O)[0];assert len(S)>=94
 L=[filter.scan(0, next(first.ids(m)), C, m) for m in S]
 return dict(n=n,count=len(L),quotient=sum(r['projected'] for r in L),classes=sum(r['classes'] for r in L),live=[r for r in L if r['live']])
if __name__=='__main__':print(json.dumps(check(sys.argv[1]),indent=2))
