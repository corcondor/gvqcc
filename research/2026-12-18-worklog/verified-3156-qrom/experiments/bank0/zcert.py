from zsolve import *
old=bs([v&Y for v in H])
ss=S[:];rr=RR[:]
f,g,d=pair(144,145)
ss[144],ss[145]=f,g
for i in [144,145]:rr[i]=D[i]^term(ss[i])
for i in [149,152,153]:
 p,n=rel(i,None,3)
 sol=int(Path(f'q{i}.out').read_text())
 c=p^apply(n,sol)
 assert not checkeq(c,i)
 ss[i]=apply(S,c);rr[i]=apply(RR,c)
UU=mat(ss,190);RRR=mat(rr,35)
assert RRR==repl(UU)
A=H[:9]+UU+RRR
assert shape(A)==(145,144)
def hi(u):
 return sum(((u>>(16*i))&65535)<<(128*i+16*j)for i in range(10)for j in range(8))&F
def lo(t):return sum((65535 if (t>>(x-1)&1)else 0)<<(128*i+16*x)for i in range(10)for x in range(1,8))&F
new=[0]*35
for i,(_,_,a,b,r) in enumerate(L):
 v=(a^hi(U[2*i])^hi(UU[2*i]))&(b^hi(U[2*i+1])^hi(UU[2*i+1]))
 for j in ids(r):new[j]^=v
for j,(x,y)in enumerate(zip(delta(k),new)):
 residual=x^y^hi(RRR[j]);assert not any(desc(residual)) and residual==lo(sum((residual>>(16*j)&1)<<(j-1)for j in range(1,8)))
print('Previous high rank',shape(H[:9]+U+R),'new',shape(A),'all 35x1219 angle values agree under this tensor decomposition.')
print('early risk',[(j,rank(H[:9]+UU[2*j:]))for j in range(24,38)])
print('changed coords',list(ids(XX([0]) | reduce(lambda a,b:a|b,(x^y for x,y in zip(U,UU))))))
Path('rank145.json').write_text(json.dumps(dict(controls=UU,residual=RRR)))
