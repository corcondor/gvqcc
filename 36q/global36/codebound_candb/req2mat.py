import sys,ast,re
txt=open(sys.argv[1]).read()
req=ast.literal_eval(re.search(r'required ranks (\{.*\})',txt).group(1))
P=max(max(k) for k in req)+1; R=[[0]*P for _ in range(P)]
for (a,b),v in req.items(): R[a][b]=R[b][a]=v
print(P); [print(' '.join(map(str,r))) for r in R]
