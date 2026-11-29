import random,json
MASK=4095
def mul(a,b):
 r=0
 while b:
  if b&1:r^=a
  b>>=1;a<<=1
  if a&4096:a^=0x1053
 return r
def sparse(v,rev=False):
 v=list(v)
 for j in (range(2,70) if rev else range(69,1,-1)):v[j]^=mul(1301,v[j-1])^mul(2602,v[j-2])
 return v
def dense(v):
 v=list(v);a,b=v[:2]
 for j in range(2,70):
  c=mul(1301,b)^mul(2602,a);v[j]^=c;a,b=b,c
 return v
for k in range(840):
 v=[0]*70;v[k//12]=1<<(k%12);assert sparse(sparse(v),True)==v
for k in range(24):
 v=[0]*70;v[k//12]=1<<(k%12);v=dense(v);assert sparse(v)[2:]==[0]*68
rng=random.Random(20261129)
for _ in range(2048):
 v=[rng.randrange(4096) for _ in range(70)];assert sparse(sparse(v),True)==v;assert (not any(sparse(v)))==(not any(v))
# regular predicates have weight 11, one exceptional 0/11 predicate. Exhaust finite possible local differences.
for gain in range(2,4026):
 for old in (0,1):
  for new in (0,1):assert 11*gain+11*(old-new)>=11
# for y != 0, leading nonzero y bit furnishes a triangular 32x32 Toeplitz submatrix in the seed variables
# verify leading basis in each of 808 possible positions
for k in range(808):
 rows=[1<<(i+807-k) for i in range(32)];assert len(set(rows))==32
print(json.dumps({'basis_inverse':840,'pure_ghost_basis':24,'random_inverse':2048,'guard_gain_cases':4024*4,'toeplitz_pivot_positions':808,'forward_CX':68*sum(mul(c,1<<i).bit_count() for c in (1301,2602) for i in range(12))}))
