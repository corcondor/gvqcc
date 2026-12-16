from pathlib import Path
s=Path('build17_general.cpp').read_text()
s=s.replace('struct Rect9{', 'int dirty_lt_cost4(int lim);\nstruct Rect9{',1)
s=s.replace('for(int h=2;h<=3&&j+h<=m;h++)','for(int h=2;h<=4&&j+h<=m;h++)')
old='if(gain+dp[j+h]<=dp[j])continue;if(h>=3&&!independent9(hi,lo,y1,k,h))continue;'
new='if(h==4){int lim=n-ys[j+h-1];gain-=12+2*dirty_lt_cost4(lim)-2*flagcost9(lim);}if(gain+dp[j+h]<=dp[j])continue;if(h>=3&&!independent9(hi,lo,y1,k,h))continue;'
assert old in s;s=s.replace(old,new)
s=s.replace('long long rectangles2=0,rectangles3=0;','#include "quad4.inc"\nlong long rectangles2=0,rectangles3=0,rectangles4=0;')
old='if(h==2)rectangles2++;else rectangles3++;bool inc=false;'
new='''if(h==4){rectangles4++;bulkpower4(t,A,B,o,k,false);int y=r.ys[3],lim=n-y;for(int j=0;j<12;j++)t.ccx(847,o[3]+j,w[y]+j);dirty_lt4(t,lim,847);for(int j=0;j<12;j++)t.ccx(847,o[3]+j,w[y]+j);dirty_lt4(t,lim,847);t.hword(o[3]);bulkpower4(t,A,B,o,k,true,3);t.clearbits();for(int i=0;i<3;i++){int y0=r.ys[i],flag=886;ltflag(t,n-y0,flag);for(int j=0;j<12;j++)t.ccx(flag,o[i]+j,w[y0]+j);ltclear(t,n-y0,flag);for(int j=0;j<12;j++)t.op(80,o[i]+j,0,0,C1+12*i+j);}bulkpower4(t,A,B,o,k,true);t.clearbits(36);continue;}if(h==2)rectangles2++;else rectangles3++;bool inc=false;'''
assert old in s;s=s.replace(old,new)
s=s.replace('init5();initval();','init5();initval();initdc4();').replace('<<" tri_products="<<tri_products','<<" rectangles4="<<rectangles4<<" tri_products="<<tri_products')
Path('build18_general.cpp').write_text(s)
