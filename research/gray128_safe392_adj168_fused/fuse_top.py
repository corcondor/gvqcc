from pathlib import Path
import hashlib
p=Path("hybrid12_compact1024_top8_safe.cpp")
s=p.read_text()
assert hashlib.sha256(s.encode()).hexdigest()=="a7eeda2984c1dc3dedf8707f48ddd8984fcfd7962feda2be8c59f03a316c0cf0"
old="compare(u,v,CB);w.push(GT);for(int k=0;k<CB;k++){w.cx(u+k,v+k);w.cx(v+k,u+k);w.cx(u+k,v+k);}for(int k=0;k<12;k++){U x=PW+k,y=TOPW+12*j+k;w.cx(x,y);w.cx(y,x);w.cx(x,y);}w.pop();"
new="w.zero(GT);for(int k=0;k<CB;k++){w.cx(u+k,v+k);w.cx(u+k,GT);w.clearif(GT,v+k);w.cx(u+k,GT);}w.push(GT);for(int k=0;k<CB;k++)w.cx(v+k,u+k);for(int k=0;k<12;k++){U x=PW+k,y=TOPW+12*j+k;w.cx(x,y);w.cx(y,x);w.cx(x,y);}w.pop();for(int k=0;k<CB;k++)w.cx(u+k,v+k);"
assert s.count(old)==1
Path("safe392_fused.cpp").write_text(s.replace(old,new))
