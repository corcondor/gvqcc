// C++17. Enumerate two mutable lines, selectors s,t,s+t, six paid steps.
// State 0,1,2,3 means (s,t)=(0,0),(1,0),(0,1),(1,1).
// At each step d_i is an unknown linear form on static data.
// Ordinary states: g independent, constant b terms ignored.
// Rare state: keep the values on x=1,2,3 modulo a common complement.
// A rank-deficient family of ordinary equations allows arbitrary other
// affine directions subject to their three-input restriction.
#include <array>
#include <cstdint>
#include <algorithm>
#include <cstdlib>
#include <cstdio>
#include <cassert>
using U=unsigned;
struct Goal { U mask,base,S,T,rare; };
constexpr U G=1,F=2,E=4,D=8,C=16;
// Rare 0..3 labels = values on x=1,2 xor value on x=3. g=1.
constexpr U rare(U v) {
 return ((v&G)?1:0)^((v&F)?3:0)^((v&E)?2:0)^((v&D)?1:0)^((v&C)?1:0);
}
constexpr Goal goals[4]={{1,G,F,E,1},{2,0,G,F,2},{0,F,E,D,1},{0,0,D^C,E^C,0}};
struct Wire{
 U g,row[4];
 Wire operator^(const Wire& b) const{
  return {g^b.g,{row[0]^b.row[0],row[1]^b.row[1],row[2]^b.row[2],row[3]^b.row[3]}};
 }
};
struct Eq {
 unsigned char coef[6]={},rhs[6]={};
 bool add(U a,U b){
  while(a){
   U j=__builtin_ctz(a);
   if(!coef[j]) {coef[j]=a;rhs[j]=b;return true;}
   a^=coef[j]; b^=rhs[j];
  }
  return !b;
 }
};
struct Checks{
 Eq all,st;
 bool put(Wire w,int k){
  auto z=goals[k];
  if((w.g&7)!=z.mask)return false;
  for(U j=1;j<=2;j++){
   U a=w.row[0]^w.row[j];
   U b=(z.base^(j==1?z.S:z.T))&~G;
   if(!all.add(a,b)||!st.add(a,rare(b)))return false;
  }
  return st.add(w.row[0]^w.row[3],z.rare^rare(z.base&~G)^((w.g>>3)&1));
 }
};
struct Step{U j,erase,ctl,use,targets;};
Step path[7];
uint64_t calls[8]={},sol[8]={},endpoints=0;
int limit=6;bool verbose;
void visit(int i,Wire a,Wire b,U m,Checks eq);
void check(int i,Wire k,Wire v,U m,Checks eq,int j){
 if(j==2){
  if(__builtin_popcount(m)<=limit-i-1+1)visit(i+1,k,v,m,eq);
  return;
 }
 if(__builtin_popcount(m)>limit-i+2-j)return;
 Wire r=j?k^v:v;
 for(int g=0;g<3;g++)if(m>>(g)&1){
  Checks n=eq;
  if(n.put(r,g)){
   path[i].targets|=(g+1)<<(2*j);
   check(i,k,v,m^(1<<g),n,j+1);
   path[i].targets^=(g+1)<<(2*j);
  }
 }
 check(i,k,v,m,eq,j+1);
}
void visit(int i,Wire a,Wire b,U m,Checks eq){
 ++calls[i];
 if(!m){
  ++endpoints;
  Wire wh[]={a,b,a^b};
  for(U j=0;j<3;j++){
   Checks n=eq;
   if(n.put(wh[j],3)){
    ++sol[i];
    if(verbose&&sol[i]<=100){
      printf("depth %d endpoint %d\n",i,j);
      for(int r=0;r<i;r++){
       auto z=path[r];
       printf("%d %d %d %d   %d\n",z.j,z.erase,z.ctl,z.use,z.targets);
      }
    }
   }
  }
 }
 if(i==limit)return;
 Wire dirs[]={a,b,a^b};
 for(U j=0;j<(i?3:2);j++){
  Wire k=dirs[j];
  for(U erase=0;erase<=1;erase++){
   if(!i&&erase)continue;
   Wire v=erase?Wire{}:dirs[(j+1)%3];
   for(U ctl:{10u,12u,6u})for(U use=0;use<=1;use++){
    if(!i&&j==1&&use)continue;
    Wire z=v;
    if(use)z.g^=ctl&k.g;
    for(U h=0;h<4;h++)if(ctl>>h&1)z.row[h]^=(1u<<i)^(use?k.row[h]:0);
    path[i]={j,erase,ctl,use,0};
    check(i,k,z,m,eq,0);
   }
  }
 }
}
int main(int argc,char**argv){
 if(argc>1)limit=atoi(argv[1]); assert(limit<=6&&limit>0);
 verbose=argc>2;
 visit(0,{15,{}},{},7,{});
 for(int i=0;i<=limit;i++)printf("depth %d calls %llu joined %llu\n",i,(unsigned long long)calls[i],(unsigned long long)sol[i]);
 printf("FGH calls %llu\n",(unsigned long long)endpoints);
}
