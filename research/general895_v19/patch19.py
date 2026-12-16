from pathlib import Path
s=Path('build18_general.cpp').read_text()
lo=s.index('void ltflag(');hi=s.index('constexpr int FLAGCOIN=',lo)
s=s[:lo]+'#include "prefixcmp.inc"\n'+s[hi:]
lo=s.index('void ltclear(');hi=s.index('#include "valtree.inc"',lo)
s=s[:lo]+'''void ltclear(Full&t,int lim,int flag,bool complement=false,int scratch=888){t.op(80,flag,0,0,FLAGCOIN);if(complement)t.op(144,ON,0,0,0,FLAGCOIN);if(lim>=64)t.op(144,ON,0,0,0,FLAGCOIN);else if(lim>0){t.op(129,0,0,0,0,FLAGCOIN);int p=cmp_open(t,lim,scratch);t.op(160,ON,p,0,0,FLAGCOIN);cmp_close(t,lim,scratch);t.op(1);}t.op(64,0,0,0,FLAGCOIN);}\n'''+s[hi:]
old='int flagcost9(int lim){if(lim<=0||lim>=64)return 0;int z=0;for(int b=5;b>=0;b--)if(lim>>b&1)z+=6-b;return z;}'
assert old in s;s=s.replace(old,'int flagcost9(int lim){return cmpcost(lim);}')
old='long long fcost(int i){long long z=0;for(int b=0;b<6;b++)if(i>>b&1)z+=2*(6-b)-1;return z;}'
assert old in s;s=s.replace(old,'long long fcost(int i){return i>0&&i<64?2*cmpcost(i)-1:0;}')
Path('build19_general.cpp').write_text(s)
