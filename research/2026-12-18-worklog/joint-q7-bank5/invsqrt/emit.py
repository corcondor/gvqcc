import sys,hashlib,kickmix as km
from pathlib import Path
p=Path(sys.argv[1]);out=Path(sys.argv[2])
assert hashlib.sha256(p.read_bytes()).hexdigest()=='d174b5ad0d2fbfd60f4af03559b5472be634095168368596e285b7f5d21b6e4b'
assert not out.exists()
d=['']+str(km.Circuit.from_file(str(p))).splitlines()
assert d[15907]=='CX q13 q17'
assert d[17342]=='CCZ q1 q13 q17 if b474'
assert d[17644]=='CZ q1 q31 if b474'
assert not any('b294' in z.split() for z in d[:17338])
pre=['BIT_INVERT b474','CZ q1 q31 if b474','CZ q1 q32 if b474','BIT_INVERT b474']
gates={17408,17418,17439,17449,17657,17667,17668}
drop=set()
for a,b in [(17404,17412),(17414,17422),(17435,17443),(17445,17453),(17653,17661),(17663,17672)]:
 drop.update(range(a,b+1))
lines=d[1:15907]+pre+d[15907:17338]
lines+=['PUSH_CONDITION if b293','CZ q1 q13','Z q13 if b512','CZ q13 q17 if b512','PUSH_CONDITION if b474']
lines+=d[17370:17378]+['POP_CONDITION','POP_CONDITION']
for i in range(17384,17674):
 if i in gates:lines.append(d[i]+' if b293')
 elif i in drop:continue
 elif i==17644:lines.append('CZ q1 q31')
 else:lines.append(d[i])
lines+=d[17674:]
c=km.Circuit('\n'.join(lines)+'\n');c.to_file(str(out),format='kmb')
print(len(lines),c.num_qubits,c.reaction_depth(),hashlib.sha256(out.read_bytes()).hexdigest())
