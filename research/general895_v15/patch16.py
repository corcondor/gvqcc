from pathlib import Path
s=Path('build15_general.cpp').read_text()
old='assert((int)w.size()>=n-2);t.ccx(v[0],v[1],w[0]);for(int i=2;i<n-1;i++)t.ccx(w[i-2],v[i],w[i-1]);t.op(160,w[n-3],v[n-1],0,0,coin);for(int i=n-2;i>=2;i--)t.erase(w[i-2],v[i],w[i-1]);t.erase(v[0],v[1],w[0]);flag_saved++;'
new=old.replace('t.ccx(v[0]', 't.op(129,0,0,0,0,coin);t.ccx(v[0]',1).replace('flag_saved++;','t.op(1);flag_saved++;')
assert s.count(old)==1;s=s.replace(old,new)
start=s.index(' products(t,12,12,co,cofT,s);',s.index('void phase_lb('));end=s.index('for(int i=1;i<n;i++)for(int j=0;j<12;j++)t.cx(24*i+j,j);evenpart();',start)
s=s[:start]+' tower_open(t);products(t,0,874,0,baseT,886,true,ex[(4095-k)%4095],12*k);tower_close(t);'+s[end:]
s=s.replace('void phase_lb(Full&t,int n)', '#include "guarded_tower.inc"\nvoid phase_lb(Full&t,int n)')
Path('build16_general.cpp').write_text(s)
a=Path('upstream525_build14.cpp').read_text()
st=a.index('// Degree-independent middle-product schedule.');en=a.index('void chart(',st)
b=s[:s.index('#include "dirtyblock.inc"')]+a[st:en]+s[s.index('void chart('):]
b=b.replace('initval();initdc();','initval();').replace('<<" four_blocks="<<four_blocks','<<" tri_products="<<tri_products')
Path('build17_general.cpp').write_text(b)
