#include <iostream>
#include <algorithm>
#include <cassert>
#include <vector>
#include <cstdint>
#include <cstring>
using namespace std;
using U=uint64_t;
struct row{
 U x[12];
 void read(){for(auto &u:x)cin>>u;}
 row operator&(const row& b)const{row r;for(int i=0;i<12;i++)r.x[i]=x[i]&b.x[i];return r;}
 row operator^(const row& b)const{row r;for(int i=0;i<12;i++)r.x[i]=x[i]^b.x[i];return r;}
};
int d,n,want,form[12][12][12][12],p[4],v[4],f[4],comb[4];
row W[4096],T[30],y,B[768];
int lev[768],stamp=1,cnt=0,hit=0,good=0,checks=0;
bool insert(row a,bool write=true){
 for(int i=11;i>=0;i--)while(a.x[i]){
  int c=i*64+63-__builtin_clzll(a.x[i]);
  if(lev[c]==1||lev[c]==stamp)a=a^B[c];
  else{if(write){B[c]=a;lev[c]=stamp;}return false;}
 }
 return true;
}
void check(){
 hit++;
 row X[16];int R[16]={};
 for(int i=1;i<16;i++)R[i]=R[i&(i-1)]^v[__builtin_ctz(i)],X[i]=W[R[i]];
 stamp++;
 for(int i=1;i<=8;i*=2)for(int j=1;j<i;j*=2)for(int k=1;k<n;k++)insert(X[i]&X[j]&T[k]);
 if(!insert(y^(X[1]&X[2]&X[4]&X[8]),false))return;
 good++;
 cout<<v[0]<<" "<<v[1]<<" "<<v[2]<<" "<<v[3]<<"\n";
}
#define EACH(i,a) for(int i##t=a,i;i##t&&(i=__builtin_ctz(i##t),1);i##t&=i##t-1)
void run(){
 int b=0;
 for(int j=0;j<4;j++)b|=1<<p[j];
 for(int j=0;j<4;j++)f[j]=((1<<p[j])-1)&~b;
 for(int a=f[0];a>=0;a=a?(a-1)&f[0]:-1){
  v[0]=a|1<<p[0];
  for(int e=f[1];e>=0;e=e?(e-1)&f[1]:-1){
   v[1]=e|1<<p[1];
   int q[12][12]={};
   EACH(i,v[0])EACH(j,v[1])for(int k=0;k<d;k++)for(int l=0;l<d;l++)q[k][l]^=form[i][j][k][l];
   for(int c=f[2];c>=0;c=c?(c-1)&f[2]:-1){
    v[2]=c|1<<p[2];
    int z[12]={};EACH(k,v[2])for(int l=0;l<d;l++)z[l]^=q[k][l];
    for(int h=f[3];h>=0;h=h?(h-1)&f[3]:-1){
     v[3]=h|1<<p[3];int s=0;EACH(l,v[3])s^=z[l];
     cnt++;
     if(s==want)check();
    }
   }
  }
 }
}
int main(){
 cin>>d>>n>>want;
 for(int i=0;i<d;i++)for(int j=i+1;j<d;j++)for(int k=j+1;k<d;k++)for(int l=k+1;l<d;l++){
  int t[4]={i,j,k,l},a;cin>>a;
  do{form[t[0]][t[1]][t[2]][t[3]]=a;}while(next_permutation(t,t+4));
 }
 y.read();
 for(int i=0;i<d;i++)W[1<<i].read();
 for(int i=1;i<(1<<d);i++)W[i]=W[i&(i-1)]^W[i&-i];
 for(int i=0;i<n;i++)T[i].read();
 int a;cin>>a;while(a--){row t;t.read();insert(t);}
 assert(cin);
 for(p[0]=0;p[0]<d;p[0]++)for(p[1]=p[0]+1;p[1]<d;p[1]++)for(p[2]=p[1]+1;p[2]<d;p[2]++)for(p[3]=p[2]+1;p[3]<d;p[3]++)run();
 cerr<<"TOTAL "<<cnt<<" "<<hit<<" "<<good<<" "<<checks<<endl;
}
