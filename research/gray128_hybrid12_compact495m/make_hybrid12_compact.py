from pathlib import Path
import hashlib

p = Path("compact_gauge.cpp").read_bytes()
assert hashlib.sha256(p).hexdigest() == "2bc5a24d4cc0ea866aafc88517a4e69939cef77296ed5487cbcd1abb2147ef9e"
s = p.decode()
s = s.replace("r.counts[0]==438024125", "r.counts[0]==437615779")
s = s.replace("constexpr int SAMPLE=256,TOP=2,CB=4;", "constexpr int SAMPLE=1024,TOP=8,CB=5;")
a = s.index(" vector<int> indices;")
b = s.index(" Extra w;", a)
s = s[:a] + """ vector<int> indices(N);iota(indices.begin(),indices.end(),0);mt19937 rng(20261129);shuffle(indices.begin(),indices.end(),rng);indices.resize(8);
 for(int i=0;i<N && indices.size()<12;i++){int a=C[i],v=a;for(int j=0;j<4;j++)v=mul(v,v);if(v==a&&find(indices.begin(),indices.end(),i)==indices.end())indices.push_back(i);}
 assert(NA<=12);
""" + s[b:]
out = s.encode()
assert hashlib.sha256(out).hexdigest() == "a7eeda2984c1dc3dedf8707f48ddd8984fcfd7962feda2be8c59f03a316c0cf0"
Path("hybrid12_compact1024_top8_safe.cpp").write_bytes(out)
