from pathlib import Path
import ast,json,re
data={}
for line in Path('new.log').read_text().splitlines():
    n=line[0]
    V,adds,c=re.match(r'^. (\(.*?\)) (\(.*?\)) \(([.0-9]+),',line).groups()
    data.setdefault(n,[]).append((float(c),ast.literal_eval(V),ast.literal_eval(adds)))
z={}
for n,q in data.items():
  z[n]=dict(count=len(q),minimum=min(q)[0],total=2+min(q)[0],alternatives=sorted(q)[:6])
print(json.dumps(z,ensure_ascii=False))
