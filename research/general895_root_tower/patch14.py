from pathlib import Path
s=Path('build13_general.cpp').read_text()
needle='products(t,12,12,co,cofT,s);products(t,12,co,no,normT,s);inv16prep_guarded(t,no,s+3,s+7,s,root,mb);products(t,co,s+3,iv,scaleT,s);products(t,0,iv,0,baseT,s,true,ex[(4095-k)%4095],12*k);t.hword(iv);products(t,co,s+3,0,scaleT,s,true);t.clearbits();inv16clear_guarded(t,no,s+3,s+7,s,root,mb);t.hword(no,4);products(t,12,co,0,normT,s,true);t.clearbits(4);t.hword(co);products(t,12,12,0,cofT,s,true);t.clearbits();'
assert s.count(needle)==1
s=s.replace('void phase_lb(Full&t,int n)', '#include "guarded_tower.inc"\nvoid phase_lb(Full&t,int n)')
s=s.replace(needle,'tower_open(t);products(t,0,874,0,baseT,886,true,ex[(4095-k)%4095],12*k);tower_close(t);')
Path('build14_general.cpp').write_text(s)
