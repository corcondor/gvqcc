import json
def convert(fn):
 for i,(f,x,k)in enumerate(json.load(open(fn))):
  n=len(f)+1
  print(i,n,len(k))
  for y in [x]+k:print(*(y>>(37*j)&((1<<37)-1) for j in range(n)))
if __name__=='__main__':convert('candidates.json')
