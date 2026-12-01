"""Apply to exact #527 V17 driver after generating scale_optimized.inc."""
import hashlib
from pathlib import Path
p=Path("build17_general.cpp")
raw=p.read_bytes()
assert hashlib.sha256(raw).hexdigest()=="96e594d4e542ebe7c1fac435cb60b02d87d844308c3e64a3dd0752db623488eb"
assert hashlib.sha256(Path("scale_optimized.inc").read_bytes()).hexdigest()=="0dd70c05d52486ab7cf2cc983b405203e77dc96c0a5482649c4f8b661bbfce3c"
s=raw.decode()
old="void escale(Full&t,const vector<int>&w,bool divide){int f=847,r=859,co=871,no=883,s=887,tmp=871;t.x(f);t.cx(ON,f);for(int j=0;j<12;j++)t.ccx(ON,w[0]+j,f+j);inverse(t,f,r,co,no,s);for(int i=1;i<(int)w.size();i++)scale(t,w[i],f,r,tmp,s,divide);inverse_clear(t,f,r,co,no,s);t.cx(ON,f);t.x(f);for(int j=0;j<12;j++)t.erase(ON,w[0]+j,f+j);}"
new='#include "scale_optimized.inc"\nvoid escale(Full&t,const vector<int>&w,bool divide){int f=847;t.x(f);t.cx(ON,f);for(int j=0;j<12;j++)t.ccx(ON,w[0]+j,f+j);cache_open15(t);for(int i=1;i<(int)w.size();i++){if(divide)scale_div15(t,w[i]);else scale_mul15(t,w[i]);}cache_close15(t);t.cx(ON,f);t.x(f);for(int j=0;j<12;j++)t.erase(ON,w[0]+j,f+j);}'
assert s.count(old)==1
out=s.replace(old,new).encode()
assert hashlib.sha256(out).hexdigest()=="4787d6a3aeb46ef7bf4fb4fed54e21d99bd4ecfa02254a672daf2ded4aec4ee3"
Path("build18_general.cpp").write_bytes(out)
