#include <array>
#include <cstdint>
#include <algorithm>
#include <cstdlib>
#include <cstdio>
#include <cassert>
#include <unordered_set>
using U=unsigned;using K=uint64_t;
constexpr int N=10;
constexpr U G=1,F=2,E=4,D=8,C=16,B=32,A=64;
struct Goal{U mask,S,T;};
constexpr Goal goals[]={{1,F,E},{2,F^F,F},{0,F^E,F^D},{0,E^D,E^C},{0,D^C,D^B},{0,C^B,C^A},{0,B^A,0}};
constexpr U rare(U v) {
 return ((v&G)?1:0)^((v&F)?3:0)^((v&E)?2:0)^((v&D)?1:0)^((v&C)?1:0);
}
constexpr U rare_goal[]={1,2,2,2,1,1,0};
struct Wire{
 U g,p,q,r;
 Wire operator^(const Wire& z) const{return {g^z.g,p^z.p,q^z.q,r^z.r};}
};
struct Basis{
 U m[N]={},v[N]={};
 bool add(U p,U r){
  while(p){
   int j=__builtin_ctz(p);
   if(!m[j]){m[j]=p;v[j]=r;return true;}
   p^=m[j];r^=v[j];
  }
  return r==0;
 }
 K key(Wire a,Wire b, bool st)const{
  U rows[]={a.p,a.q,b.p,b.q,a.r,b.r};
  U w[6]={},e[6]={},c[6]={};
  K out=(a.g&7)+8*(b.g&7);if(st)out=(a.g>>3)+2*(b.g>>3);
  for(int i=0;i<(st?6:4);i++){
   U p=rows[i],r=0,t=1u<<i;
   while(p){
    int j=__builtin_ctz(p);
    if(m[j]){p^=m[j];r^=v[j];continue;}
    int h=0;
    for(;h<i;h++)if(w[h]&&__builtin_ctz(w[h])==j){p^=w[h];r^=e[h];t^=c[h];break;}
    if(h==i)break;
   }
   if(p){w[i]=p;e[i]=r;c[i]=t;}
   else if(st)out|=(K(t)|(K(r)<<6))<<(2+8*i);else out|=(K(t)|(K(r)<<4))<<(6+11*i);
  }
  return out;
 }
};
struct FullKey {
 K first,second;
 bool operator==(const FullKey&h)const{return first==h.first&&second==h.second;}
};
struct Hasher {size_t operator()(const FullKey&k)const{
 return k.first^(k.second*0x9e3779b97f4a7c15ul);
}};
struct Sys{
 Basis all,st;
 bool hit(Wire w,U k){
  return (w.g&7)==goals[k].mask&&all.add(w.p,goals[k].S)&&all.add(w.q,goals[k].T)
      &&st.add(w.p,rare(goals[k].S))&&st.add(w.q,rare(goals[k].T))
      &&(k>=5 || st.add(w.r,rare_goal[k]^(w.g>>3)));
 }
};
std::unordered_set<FullKey,Hasher> memo[11];
uint64_t hits=0,calls[11];
U step[11][6];
const char* names="GHFEDCB";
bool compatible(Wire w,U m,Sys eq){
 if((w.g&7)&~(m&3u))return false;
 // Coefficients of G,H are fixed by the 0 and S components of g.
 U y=m&~3u;
 for(U z=y;;z=(z-1)&y){
  unsigned sm=z|(w.g&3);
  if(sm){
   U r=0,s=0,t=0;
   while(sm){
    U j=__builtin_ctz(sm);sm&=sm-1;
    r^=rare_goal[j];s^=goals[j].S;t^=goals[j].T;
   }
   Sys n=eq;
   if(n.all.add(w.p,s)&&n.all.add(w.q,t)
     &&n.st.add(w.p,rare(s))&&n.st.add(w.q,rare(t))
     &&((z&96)||n.st.add(w.r,r^(w.g>>3))))return true;
  }
  if(!z)break;
 }
 return false;
}
void visit(int i,U a1,U a2,U a3,Wire a,Wire b,U m,Sys eq);
void take(int i,U a1,U a2,U a3,Wire k,Wire z,U m,Sys eq,int j){
 if(j==2){
   if(__builtin_popcount(m)<=11-i)visit(i+1,a1,a2,a3,k,z,m,eq);
   return;
 }
 Wire r=j?k^z:z;
 for(U h=0;h<7;h++)if((m>>h&1)&&(r.g&7)==goals[h].mask){
   Sys w=eq;if(!w.hit(r,h))continue;
   step[i][4+j]=h+1;
   take(i,a1,a2,a3,k,z,m^(1<<h),w,j+1);
   step[i][4+j]=0;
 }
 take(i,a1,a2,a3,k,z,m,eq,j+1);
}
void visit(int i,U a1,U a2,U a3,Wire a,Wire b,U m,Sys eq){
 ++calls[i];
 if(!m){
  hits++;
  if(hits<=5000){
   for(int j=0;j<i;j++){for(U h:step[j])printf("%u ",h);puts("");}
   fflush(stdout);
  }
  return;
 }
 if(i==10)return;
 U mask=(a.g|b.g)&3;
 if(mask!=0&&mask!=3)return;
 if((m&3)&&!mask)return;
 if(i>2){
  K s=eq.all.key(a,b,false);
  K key=s|K(m)<<50|K(a1)<<57|K(a2)<<60;
  if(!memo[i].insert({key,eq.st.key(a,b,true)}).second)return;
 }
 Wire dirs[]={a,b,a^b};
 int deficit=__builtin_popcount(m)-(10-i);
 if(deficit>0){
  int count=0;
  for(auto w:dirs){
   if(compatible(w,m,eq))++count;
   if(count&&deficit==1)break;
  }
  if(!count||(deficit==2&&count<3))return;
 }

 for(U j=0;j<(i?3:2);j++){
  Wire k=dirs[j];
  for(U erase=0;erase<=1;erase++){
   if(!i&&erase)continue;
   Wire v=erase?Wire{}:dirs[(j+1)%3];
   for(U ctl:{2u,4u,6u})for(U use=0;use<=1;use++){
    if(!i&&j==1&&use)continue;
    U n1=a1+(ctl==2),n2=a2+(ctl==4),n3=a3+(ctl==6);
    if(n1>4||n2>3||n3>4)continue;
    Wire z=v;
    if(use)z.g^=(ctl==6?ctl:ctl+8)&k.g;
    if(ctl!=6)z.r^=(1u<<i)^(use?k.r:0);
    if(ctl&2)z.p^=(1u<<i)^(use?k.p:0);
    if(ctl&4)z.q^=(1u<<i)^(use?k.q:0);
    step[i][0]=j;step[i][1]=erase;step[i][2]=ctl;step[i][3]=use;
    take(i,n1,n2,n3,k,z,m,eq,0);
   }
  }
 }
}
int main(){
 visit(0,0,0,0,{15,0,0,0},{},127,{});
 for(int i=0;i<=10;i++)printf("%d %lu %zu\n",i,calls[i],memo[i].size());printf("hits %lu\n",hits);
}
