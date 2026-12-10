from pathlib import Path
p=Path('integrated_shared.cpp')
s=p.read_text()
s=s.replace('U phase=0,seed=772113;', 'U phase=0,seed=772113,executed=0;vector<U> scope{~U(0)};')
a='if(ar==3)paid++;U a=g.t&128?cl[g.k]:~U(0);switch(g.t){'
b='if(ar==3)paid++;if(g.t==129){scope.push_back(scope.back()&cl[g.k]);return;}if(g.t==1){assert(scope.size()>1);scope.pop_back();return;}U a=scope.back()&(g.t&128?cl[g.k]:~U(0));if(ar==3)executed+=__builtin_popcountll(a);switch(g.t){'
assert a in s
s=s.replace(a,b).replace('case 64:cl[g.m]=0;break;', 'case 64:case 192:cl[g.m]&=~a;break;case 65:case 193:cl[g.m]|=a;break;case 66:case 194:cl[g.m]^=a;break;case 16:phase^=a&q[g.a];break;case 32:phase^=a&q[g.a]&q[g.b];break;')
s=s.replace('phase^=q[g.a]&r;q[g.a]=0;cl[g.m]=r;', 'phase^=q[g.a]&r&a;q[g.a]&=~a;cl[g.m]=(cl[g.m]&~a)|(r&a);')
s=s.replace('"; conversion "<<conv','"; executed mean "<<double(w.executed)/64<<"; conversion "<<conv')
assert 'scope.push_back' in s and 'case 193:' in s and 'q[g.a]&=~a' in s
p.write_text(s)
p=Path('build_replay.py')
s=p.read_text().replace('<<", errors=0', '<<", executed mean="<<double(w.executed)/64<<", errors=0')
p.write_text(s)
