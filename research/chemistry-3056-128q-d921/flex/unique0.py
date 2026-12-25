"""Adapt D914's rank-two lift verifier to a different Bank 0 certificate."""
from pathlib import Path
import sys,json
import heavy
def check(src):
 p=Path(heavy.__file__)
 code=p.read_text()
 marker="(Path(__file__).resolve().parent.parent/'base'/f'certs/optimized{k}.json')"
 assert code.count(marker)==1
 code=code.replace(marker,"source")
 env={'__name__':'bank0check','source':Path(src)}
 exec(compile(code,'audit_new_bank0','exec'),env)
 R=env['check_solutions'](0)
 assert R['rigid']==94 and R['forced']==232
 return R
if __name__=='__main__':print(json.dumps(check(sys.argv[1]),indent=2))
