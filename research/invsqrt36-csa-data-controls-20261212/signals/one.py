from full import *
rows=str(kickmix.Circuit.from_file('dynamic36.kmb')).splitlines()[23:]
i=rows.index('CCX q17 q28 q30',19382)
print(i,rows[i-6:i+2])
z=sym.State()
z.apply(rows[:i]);X=[x.get(frozenset(),0)for x in z.q]
assert all(not p for x in z.q for p in x)
w=[13,17,28,29,9,25]
H=[682,409,120,7,40,561];U=[X[i]for i in w]
def m(v):return xor(U,solve(basis(H)[0],v))
for d in [2,3]:
 a=m(7);b=m(155);c=m(258)
 u=a&(c if d==2 else b)
 g1=a&X[2]^(b^c)&(X[21]^X[26])^u&X[0]
 g2=a&(X[3]^X[5])^b&(X[3]^X[11]^X[20])^c&(X[15]^X[20]^X[34])^u&X[3]
 print(d,(g1^X[7]).bit_count(),(g2^X[14]).bit_count(),flush=True)
 assert g1==X[7] and g2==X[14]
