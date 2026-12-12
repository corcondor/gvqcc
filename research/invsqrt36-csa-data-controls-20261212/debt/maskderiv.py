import ast,itertools
s=open('d3.log').read().splitlines()[2]
L=ast.literal_eval(s[s.index('['):s.index(']')+1]);J=sorted(set(sum(L,())))
def p(x):return sum(all(x>>J.index(i)&1 for i in w)for w in L)&1
f=[p(i)for i in range(1<<len(J))]
print(J,len(f),[m for m in range(len(f))if all(y^f[k^m]for k,y in enumerate(f))])
