#include<bits/stdc++.h>
using namespace std;
using col=array<int,10>;
struct M{col t;
int operator()(int x)const{int y=0;while(x){y^=t[__builtin_ctz(x)];x&=x-1;}return y;}
M operator*(const M&a)const{M w;for(int j=0;j<10;j++)w.t[j]=(*this)(a.t[j]);return w;}
int rk(const M&a)const{int r=0,b[10]={};for(int j=0;j<10;j++){int x=t[j]^a.t[j];while(x){int k=__builtin_ctz(x);if(!b[k]){b[k]=x;r++;break;}x^=b[k];}}return r;}
bool inv(M&a)const{
 int b[10]={},v[10]={};for(int j=0;j<10;j++){
 int x=t[j],y=1<<j;while(x){int k=__builtin_ctz(x);if(!b[k]){b[k]=x;v[k]=y;break;}x^=b[k];y^=v[k];}if(!x)return false;}
 for(int j=0;j<10;j++){int x=1<<j,y=0;while(x){int k=__builtin_ctz(x);x^=b[k];y^=v[k];}a.t[j]=y;}return true;}
};
constexpr int N=1<<14;
M A[N],B[N];
int G[14],D[14],S[14]={614,409,53,714,2,621,470,699,237,569,478,807,109,3};
int swap56(int i){return (i&~96)|((i&32)<<1)|((i&64)>>1);}
vector<int> inv;
long long good[12],ctW=0,tot=0;
vector<int> Mlookup[1024][1024];
void search(int i,int j,const M&t){
 for(int v=1;v<1024;v++){
  int L[11],O[11];L[0]=v;O[0]=A[i](v);for(int k=1;k<=10;k++){L[k]=t(L[k-1]);O[k]=A[i](L[k]);}
  vector<int> H[11];bool ok=true;
  for(int s=2;s<=10;s++){
   for(int m:Mlookup[v][O[s]]){
    bool yes=true;
    for(int k=1;k<=10-s;k++)if(A[m](L[k])!=O[k+s]){yes=false;break;}
    if(yes)H[s].push_back(m);
   }
   if(H[s].empty()){ok=false;break;}
   if(s==2){
    M W;copy(L,L+10,W.t.begin());M iv;
    if(!W.inv(iv)){ok=false;break;}
   }
   good[s]++;
  }
  if(!ok)continue;
  ctW++;
  long long cnt=1;
  for(int s=2;s<=10;s++)cnt*=H[s].size();tot+=cnt;
  cout<<i<<" "<<j<<" "<<v;
  for(int s=2;s<=10;s++){cout<<" "<<H[s].size();for(int m:H[s])cout<<" "<<m;}
  cout<<"\n";
 }
}
int main(){
 for(int&i:G)cin>>i;for(int&i:D)cin>>i;
 for(int m=0;m<N;m++){
 for(int j=0;j<10;j++){
 int x=1<<j,y=x,p=0;
 for(int i=0;i<14;i++)if((m>>i&1)&&(__builtin_parity(p&G[i])^__builtin_parity(swap56(x)&S[i]))){p^=1<<i;y^=D[i];}
 A[m].t[j]=y;
 }
 if(A[m].inv(B[m]))inv.push_back(m);
 }
 cerr<<"invertible "<<inv.size()<<endl;
for(int m=0;m<N;m++)for(int x=1;x<1024;x++)Mlookup[x][A[m](x)].push_back(m);long long ct=0,conj=0;
 for(int i:inv)for(int j:inv){
  if(__builtin_popcount(i^j)<9)continue;
  if(A[i].rk(A[j])!=9)continue;ct++;
  M t=B[i]*A[j];bool ok=true;
  for(int k=0;k<10&&ok;k++){
   int x=1<<k,y=0;for(int h=0;h<=10;h++){if(0x58d>>h&1)y^=x;x=t(x);}
   if(y)ok=false;
  }
  if(ok){conj++;search(i,j,t);}
 }
 for(long long v:good)cerr<<v<<" ";cerr<<endl;cerr<<"ctW "<<ctW<<" configs "<<tot<<endl;cerr<<"ct "<<ct<<" conj "<<conj<<endl;
}
