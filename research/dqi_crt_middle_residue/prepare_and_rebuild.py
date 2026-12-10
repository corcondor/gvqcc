# Reconstructed source from observed Vercel commands; require exact SHA before reuse.
from pathlib import Path
import urllib.request, subprocess, sys, hashlib, json
BASE="https://raw.githubusercontent.com/corcondor/gvqcc/e18fe95cabd6abe0f3ba833cc9b9391711f4b248/research/dqi889-class-moments-20261210/"
PREV="https://raw.githubusercontent.com/corcondor/gvqcc/69224b439d514e3ef53372aeacb306a2be5531cd/research/norm_raw_stream/"
def fetch(base,p,d=None):
 q=Path(d or p);q.parent.mkdir(parents=True,exist_ok=True)
 q.write_bytes(urllib.request.urlopen(base+p).read())
for f in "source/divisor_fraction.cpp source/rank34_tail.cpp crt-witt-phase/residue_hmr.cpp source/support/gates.hpp source/support/integer_labels.hpp source/support/inverse12.hpp source/support/projected_syndrome_basis.hpp source/support/rank42.hpp source/support/small_ranks.hpp source/support/tower.hpp source/support/truncated_series.hpp source/support/kmb_writer.hpp source/support/bits/stdc++.h source/LICENSE source/NOTICE".split():fetch(BASE,f)
for f in ["make_kmb.py","test_native.py","normraw.cpp"]:fetch(PREV,f)
fetch("https://raw.githubusercontent.com/corcondor/gvqcc/6b903aff8b03c0e49839cdc27de9a2d61b0cc56c/research/qv2_889_restricted19/","gf64_restricted.py")
p=Path('crt-witt-phase/residue_hmr.cpp');s=p.read_text()
s=s.replace('vector<char> buffer;', 'vector<char> buffer; array<ofstream,10> streams;')
s=s.replace('buffer.reserve(1 << 20); }','buffer.reserve(1 << 20); if (which==-1) for(int i=1;i<=9;i++) streams[i].open("plane"+to_string(i)+".bin",ios::binary); }')
s=s.replace('if (!which) lengths[plane] += sizeof(T);','if (which<=0) lengths[plane] += sizeof(T);\n        if(which==-1) { streams[plane].write(reinterpret_cast<const char*>(&entry),sizeof(T)); return; }')
p.write_text(s)
p=Path('source/divisor_fraction.cpp');s=p.read_text().replace('void contract(const Row& row) {','void contract_pre(const Row& row) {',1)
assert s.count('    invert_series(row);\n')==1
s=s.replace('    invert_series(row);\n','}\nvoid contract_post(const Row& row) {\n    const auto& w=row.moment_order; const int r=row.size();\n',1)
s=s.replace('void assemble(const Row& row) {','void contract(const Row& row){contract_pre(row);invert_series(row);contract_post(row);}\nvoid joint_assemble_core(const Row& row);\nvoid assemble(const Row& row) {',1)
a=s.index('    for (int h = r-1; h >= 1; --h) {');b=s.index('    active(row);',a);s=s[:a]+'    joint_assemble_core(row);\n'+s[b:];p.write_text(s)
import gf64_restricted as g
lines=['// SPDX-License-Identifier: Apache-2.0','// Derived from corcondor/gvqcc PR #501 (QV2; retain upstream attribution).','void inverse19_xor(const Vec& source,const Vec& target){','    Vec q=source;q.insert(q.end(),target.begin(),target.end());q.push_back(-1);for(int i=882;i<=887;i++)q.push_back(i);']
for ln in g.tape():
 t=ln.split();op=t[0];w=[int(a[1:]) for a in t[1:] if a.startswith('q')];guard=int(t[-1][1:]) if 'if' in t else None
 assert 12 not in w
 a=[f'q[{i}]' for i in w]
 if op=='HMR':lines.append(f'    hmr({a[0]},joint_coin+{int(t[-1][1:])});');continue
 if guard is not None:lines.append(f'    tape.push_back({{129,0,0,0,joint_coin+{guard}}});')
 if op in ('CX','CCX','X'):lines.append(f'    {dict(CX="cx",CCX="cc",X="x")[op]}({",".join(a)});')
 elif op=='SWAP':lines.append(f'    tape.push_back({{34,U({a[0]}),U({a[1]})}});')
 elif op=='Z':lines.append(f'    tape.push_back({{16,U({a[0]})}});')
 elif op=='CZ':lines.append(f'    tape.push_back({{32,U({a[0]}),U({a[1]})}});')
 else:raise ValueError(op)
 if guard is not None:lines.append('    tape.push_back({1});')
lines+=['}'];Path('crt-witt-phase/inverse19.hpp').write_text('\n'.join(lines)+'\n')
s=Path('test_native.py').read_text().replace('range(49140,49154)','range(49140,49191)')
a=s.index('   counts=');b=s.index('   Q=',a)
s=s[:a]+'''   M=[r.randrange(2) for _ in range(49140)]
   if k==1:
    M=[0]*49140
    if idx:
     a=idx[0]; bit=next(i for i in range(12) if es[0]>>i&1)
     M[12*a+bit]=1
   want=sum(M[12*a+b]*((e>>b)&1) for a,e in zip(idx,es) for b in range(12))%2
'''+s[b:];Path('test_rawphase.py').write_text(s)
subprocess.run([sys.executable,'-m','ziglang','c++','-O3','-std=c++20','-I','source/support','crt-witt-phase/rawphase.cpp','-o','rawphase'],check=True)
with open('geometry.txt','w') as f:subprocess.run(['./rawphase','-1'],stdout=f,check=True)
with open('rebuilt.json','w') as f:subprocess.run([sys.executable,'make_kmb.py'],stdout=f,check=True)
actual=json.loads(Path('rebuilt.json').read_text())['sha256']
expected='a7b6874c1dc4f5cae25910e387610a5d7010ab3179d592a89df50d83ed9c7317'
assert actual==expected,(actual,expected)
subprocess.run([sys.executable,'-u','test_rawphase.py'],check=True)
