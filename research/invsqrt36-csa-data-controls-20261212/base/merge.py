"""Combine nonoverlapping contributions, checking the full boundary against the given CSA circuit."""
import sym,kickmix,hashlib
from expected import count
from pathlib import Path
def read(fn,sha):
 assert hashlib.sha256(Path(fn).read_bytes()).hexdigest()==sha
 return str(kickmix.Circuit.from_file(fn)).splitlines()
def main():
 p=read('csa5_merged36.kmb','f5f462889794905dc385d7c46a7f7b74b3275da1f98440b7b022dfdfd2facf1f')
 d=read('double36.kmb','8cf79831ee51e2f84c7389dfce6d40499f1dc48ee63166455c2c8d386fc6fab0')
 a=p[23:];b=d[23:]
 assert p[:23]==d[:23] and a[:15873]==b[:15873] and a[15957:18957]==b[15961:18961] and a[-26:]==b[-26:]
 new=p[:23+18957]+b[18961:]
 name='csa_double36.kmb'
 kickmix.Circuit('\n'.join(new)+'\n').to_file(name,format='kmb')
 assert str(kickmix.Circuit.from_file(name)).splitlines()==new
 v=count(name);print(v,flush=True)
 assert (v['mean_paid'],v['qubits'],v['mean_rot'],v['mean_T'])==(1424.9375,36,33,5.5)
 u=sym.State();u.apply(a[:18957]);A=u.fork();B=u.fork()
 A.apply(a[18957:-26],True);B.apply(b[18961:-26],True)
 assert A.q==B.q and A.rot==B.rot and A.sign==B.sign and A.stack==B.stack
 assert all(len(z.hmr)==len(set(z.hmr)) for z in [A,B])
 bad={k for k in A.bits.keys()|B.bits.keys() if A.bits.get(k)!=B.bits.get(k)}
 assert not bad.intersection(' '.join(a[-26:]).split())
 print('PASS',sym.N,'inputs, arbitrary outcomes, 36 wires, angles, phases, stack and live classical bits')
if __name__=='__main__':main()
