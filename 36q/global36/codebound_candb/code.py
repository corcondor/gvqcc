import sys,ast,re
txt=open(sys.argv[1]).read(); L=int(sys.argv[2])
req=ast.literal_eval(re.search(r'required ranks (\{.*\})',txt).group(1))
P=max(max(k) for k in req)+1
R=[[0]*P for _ in range(P)]
for (a,b),v in req.items(): R[a][b]=R[b][a]=v
pc=[bin(i).count('1') for i in range(1<<L)]
sols=[]
c=[0]*P
order=sorted(range(1,P),key=lambda p:-sum(R[p]))  # most constrained first
def dfs(k,assigned):
    if k==len(order): sols.append(list(c)); return len(sols)>=5
    p=order[k]
    for v in range(1<<L):
        if all(pc[v^c[q]]>=R[p][q] for q in assigned):
            c[p]=v
            if dfs(k+1,assigned+[p]): return True
    return False
dfs(0,[0])
print('L',L,'codes found',len(sols))
for s in sols[:3]: print([format(v,'0%db'%L) for v in s])
