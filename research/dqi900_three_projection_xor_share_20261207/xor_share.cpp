#include "audit/kmb.hpp"
#include <iostream>
#include <fstream>
#include <filesystem>
#include <string>
#include <memory>
#include <bit>
using L=uint32_t;
struct Writer{std::ofstream f[10];U sizes[10]{};std::string stem;Writer(std::string s):stem(s){for(int i=1;i<=9;i++){f[i].open(stem+".col"+std::to_string(i),std::ios::binary);assert(f[i]);}}void put(int i,L x){if(i==1){uint8_t y=x;f[i].write((char*)&y,1);sizes[i]++;}else{f[i].write((char*)&x,4);sizes[i]+=4;}}void emit(Op o){put(1,o.raw);switch(o.arity()){case 1:put(7,o.a);break;case 2:put(5,o.a);put(6,o.b);break;case 3:put(2,o.a);put(3,o.b);put(4,o.t);break;}if(o.raw&64)put(8,o.m);if(o.raw&128)put(9,o.c);}void finish(KMB&k,I B){for(int i=1;i<=9;i++){f[i].close();}std::ofstream out(stem,std::ios::binary);assert(out);unsigned char h[104];memcpy(h,k.p,104);memcpy(h+24,&B,4);U n[6]={sizes[1],sizes[2]/4,sizes[5]/4,sizes[7]/4,sizes[8]/4,sizes[9]/4};memcpy(h+32,n,48);out.write((char*)h,104);std::vector<char>buf(8*1024*1024);for(U p=104;p<k.size;){U t=rd(k.p+p),n=rd(k.p+p+8);p+=16;U z=t>=1&&t<=9?sizes[t]:n;out.write((char*)&t,8);out.write((char*)&z,8);if(t>=1&&t<=9){std::ifstream in(stem+".col"+std::to_string(t),std::ios::binary);while(in){in.read(buf.data(),buf.size());out.write(buf.data(),in.gcount());}in.close();std::filesystem::remove(stem+".col"+std::to_string(t));}else out.write((char*)k.p+p,n);p+=n;}assert(out.good());}};
int main(int argc,char**argv){
 assert(argc>=2); KMB k(argv[1]); std::unique_ptr<Writer>w;
 if(argc==3)w=std::make_unique<Writer>(argv[2]);
 std::vector<uint16_t> masks(k.B); std::vector<int8_t> source(k.B,-1);
 std::vector<I> ts,ss;ts.reserve(8192);ss.reserve(12);
 U n=0,outn=0,blocks=0,improved=0,removed=0,shared=0,oldxor=0,newxor=0,maxsave=0;
 auto emit=[&](Op o){if(w)w->emit(o);outn++;};
 auto cx=[&](I a,I b){emit(Op{194,0,0,0,b,a});};
 auto flush=[&](){
  if(!n)return;
  blocks++;oldxor+=n;U start=outn;
  std::vector<I> groups[64];
  for(int offset=0;offset<(int)ss.size();offset+=6){
   for(I t:ts){unsigned m=(masks[t]>>offset)&63u;if(m)groups[m].push_back(t);}
   unsigned cur=0; U direct=0,chosen=0; bool use[64]{};
   for(int i=1;i<64;i++){unsigned m=i^(i>>1);U count=groups[m].size();if(!count)continue;
      unsigned pc=std::popcount(m),steps=std::popcount(m^cur);
      direct+=count*pc;
      if(count*(pc-1)>steps){use[m]=true;chosen+=steps+count;cur=m;}
      else chosen+=count*pc;
   }
   if(cur)chosen++;
   bool allow=chosen<direct;cur=0;
   for(int i=1;i<64;i++){unsigned m=i^(i>>1);if(groups[m].empty())continue;
     if(allow&&use[m]){
       for(unsigned q=m^cur;q;q&=q-1)cx(ss[offset+std::countr_zero(q)],k.B);
       cur=m;shared++;
       for(I t:groups[m])cx(k.B,t);
     } else for(I t:groups[m])for(unsigned q=m;q;q&=q-1)cx(ss[offset+std::countr_zero(q)],t);
     groups[m].clear();
   }
   if(cur)emit(Op{64,0,0,0,k.B,0});
  }
  U used=outn-start;assert(used<=n);newxor+=used;
  if(used<n){improved++;removed+=n-used;maxsave=std::max(maxsave,n-used);}
  for(I x:ts)masks[x]=0;
  for(I x:ss)source[x]=-1;
  ts.clear();ss.clear();n=0;
 };
 std::vector<uint8_t> target(k.B);
 auto clearflush=[&](){for(I x:ts)target[x]=0;flush();};
 for(U i=0;i<k.N;i++){
  auto o=k.next(i);
  if(o.raw!=194||o.m==o.c){clearflush();emit(o);continue;}
  assert(o.m<k.B&&o.c<k.B);
  if(target[o.c]||source[o.m]>=0||(source[o.c]<0&&ss.size()==12)||n>=65536)clearflush();
  if(source[o.c]<0){source[o.c]=ss.size();ss.push_back(o.c);}
  if(!target[o.m]){target[o.m]=1;ts.push_back(o.m);}
  masks[o.m]^=uint16_t(1u<<source[o.c]);n++;
  if(i&&i%20000000==0)std::cerr<<"progress "<<i<<" saved "<<removed<<"\n";
 }
 clearflush();k.check();assert(k.N-outn==removed);
 std::cerr<<"blocks "<<blocks<<" improved "<<improved<<" shared "<<shared<<" max "<<maxsave<<" XOR "<<oldxor<<" -> "<<newxor<<" total "<<k.N<<" -> "<<outn<<" saved "<<removed<<"\n";
 if(w)w->finish(k,k.B+1);
}
