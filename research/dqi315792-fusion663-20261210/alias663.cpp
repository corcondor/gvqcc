#include "kmb.hpp"
#include <iostream>
#include <fstream>
#include <filesystem>
#include <map>
#include <string>
using namespace std;
struct Writer{ofstream f[10];U sizes[10]{};string stem;Writer(string s):stem(s){for(int i=1;i<=9;i++){f[i].open(stem+".col"+to_string(i),ios::binary);assert(f[i]);}}void put(int i,I x){if(i==1){uint8_t y=x;f[i].write((char*)&y,1);sizes[i]++;}else{f[i].write((char*)&x,4);sizes[i]+=4;}}void emit(Op o){put(1,o.raw);switch(o.arity()){case 1:put(7,o.a);break;case 2:put(5,o.a);put(6,o.b);break;case 3:put(2,o.a);put(3,o.b);put(4,o.t);break;}if(o.raw&64)put(8,o.m);if(o.raw&128)put(9,o.c);}void finish(KMB&k,I B){for(int i=1;i<=9;i++)f[i].close();ofstream out(stem,ios::binary);unsigned char h[104];memcpy(h,k.p,104);memcpy(h+24,&B,4);U n[6]={sizes[1],sizes[2]/4,sizes[5]/4,sizes[7]/4,sizes[8]/4,sizes[9]/4};memcpy(h+32,n,48);out.write((char*)h,104);vector<char>buf(8*1024*1024);for(U p=104;p<k.size;){U t=rd(k.p+p),n=rd(k.p+p+8);p+=16;U z=t>=1&&t<=9?sizes[t]:n;out.write((char*)&t,8);out.write((char*)&z,8);if(t>=1&&t<=9){ifstream in(stem+".col"+to_string(t),ios::binary);while(in){in.read(buf.data(),buf.size());out.write(buf.data(),in.gcount());}in.close();filesystem::remove(stem+".col"+to_string(t));}else out.write((char*)k.p+p,n);p+=n;}assert(out.good());}};


// Apply only classical storage aliasing to the exact 315792 physical body.
#include <set>
#include <numeric>
int main(int argc,char**argv){
 assert(argc==5);KMB k(argv[1]);assert(k.Q==900&&k.N==49463010&&k.B==1405026);
 ifstream lf(argv[2]),af(argv[3]);vector<I>live;set<I>safe;I v;while(lf>>v)live.push_back(v);while(af>>v)safe.insert(v);
 constexpr I winner=1396713;
 assert(live.size()==8292&&safe.size()==8268);
 vector<I>mp(k.B);iota(mp.begin(),mp.end(),0);set<I>dest;
 for(I j=0;j<live.size();j++)if(safe.count(live[j])){assert(live[j]<winner);mp[live[j]]=winner+j;assert(dest.insert(winner+j).second);}
 // Neither the public logical bit register nor the public output may be renamed.
 for(U p=104;p<k.size;){U t=rd(k.p+p),sz=rd(k.p+p+8);p+=16;if(!t){I l,z;memcpy(&l,k.p+p,4);memcpy(&z,k.p+p+4,4);for(I j=0;j<z;j++){I a;memcpy(&a,k.p+p+8+l+4*j,4);if(!(a>>31))assert(!safe.count(a)&&!dest.count(a));}}p+=sz;}
 auto copyop=[&](U j){I b=live[j/2];return j%2?Op{194,0,0,0,b,winner+I(j/2)}:Op{64,0,0,0,b,0};};
 U total=2*live.size(),match=0,begin=0,end=0,closing=0;int depth=0,anchor=-1;U npaid=0,nhmr=0;
 for(U i=0;i<k.N;i++){
   Op o=k.next(i);npaid+=o.paid();nhmr+=o.code()==80;
   if(!end){if(o==copyop(match)){if(!match){begin=i;anchor=depth;}if(++match==total){end=i+1;assert(depth==anchor&&anchor>0);}}else{match=0;if(o==copyop(0)){begin=i;anchor=depth;match=1;}}}
   else if(!closing&&depth<anchor)closing=i;
   if(end&&i>=end){if(o.raw&64){assert(!dest.count(o.m));if(closing)assert(!safe.count(o.m));}if(o.raw&128){I c=o.c&0x7fffffff;assert(!dest.count(c));if(closing)assert(!safe.count(c));}}
   if(o.code()==1){depth+=o.cond()?1:-1;assert(depth>=0);}
 }
 k.check();assert(depth==0&&end==begin+total&&closing>end);std::fill(std::begin(k.off),std::end(k.off),0);
 Writer wr(argv[4]);U dropped=0,aliases=0,paid=0,hmr=0;
 for(U i=0;i<k.N;i++){
  Op o=k.next(i);if(i>=begin&&i<end&&safe.count(live[(i-begin)/2])){assert(o==copyop(i-begin));dropped++;continue;}
  if(i>=end&&i<closing){if(o.raw&64){I b=o.m;o.m=mp.at(b);aliases+=o.m!=b;}if(o.raw&128){I b=o.c&0x7fffffff;o.c=(o.c&0x80000000)|mp.at(b);aliases+=(o.c&0x7fffffff)!=b;}}
  paid+=o.paid();hmr+=o.code()==80;wr.emit(o);
 }
 k.check();assert(dropped==2*safe.size()&&paid==npaid&&hmr==nhmr);wr.finish(k,k.B);assert(wr.sizes[1]==k.N-dropped);
 cout<<"copy_start "<<begin<<" copy_end "<<end<<" scope_end "<<closing<<" dropped "<<dropped<<" aliases "<<aliases<<" old_ops "<<k.N<<" new_ops "<<wr.sizes[1]<<" static_paid "<<paid<<" HMR "<<hmr<<endl;
}
