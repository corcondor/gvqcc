from life import *
rows=json.load(open('external.json'))
Q=[sum(((v>>i)&1)<<k for k,(j,v)in enumerate(rows))for i in range(36)]
T=[1,27,21,7,9,30,34]
extra=[j for j in range(36)if j not in T+[14,15,18]]
for n,g in enumerate(gs):
 V=[(1<<len(rows))-1]+[Q[j]for j in T]
 for a,b,c in g:V.append((ev(a,V)&ev(b,V))^ev(c,V))
 A=V+[Q[j]for j in extra]
 m=rank(quad(A))-rank(quad(V));print(n,len(extra),rank(V),rank(quad(V)),m)
 assert m==17*26+325
