#include <bits/stdc++.h>
using namespace std;
using V=uint64_t;
struct Basis {
 V t[64]={}; int f[64]={};
 void add(V x,int y){
  while(x){int i=__builtin_ctzll(x);if(!t[i]){t[i]=x;f[i]=y;return;}x^=t[i];y^=f[i];}
  abort();
 }
 int solve(V x)const{
  int y=0;
  while(x){int i=__builtin_ctzll(x);if(!t[i])return -1;x^=t[i];y^=f[i];}
  return y;
 }
};
V W[64]; long long cnt[6][3]={};
int seen_after(int k,int h,int seen){
 for(int x:{k,h,k^h})if(x==2||x==4||x==8)seen|=x;
 return seen;
}
int rank3(int a,int b){return (a!=0)+(b!=0&&a!=b);}
int need(int k,int h,int seen){
 int code=~(14&~seen);
 return 3-__builtin_popcount(seen)-rank3(k,h)+rank3(k&code,h&code);
}
struct Solver {
 Basis B;
 V D[64],memo[64]={};
 int H;
 Solver(Basis b,V*d,int h):B(b),H(h){memcpy(D,d,sizeof(D));}
 void go(int a,int b,int seen,int depth){
  if(need(a,b,seen)+depth>5)return;
  ++cnt[depth][H];
  if(seen==14){cout<<"hit at "<<depth<<"\n";exit(1);}
  if(depth==5)return;
  int L[]={0,a,b,a^b};
  sort(L,L+4);int n=unique(L,L+4)-L;
  for(int ii=0;ii<n;ii++){
   int k=L[ii];
   if(depth==0&&!k)continue; // Affine product with no preserved d can keep d as spectator.
   int id=16<<H;
   bool fresh=H<2 && need(k,id,seen)+depth+1<=5;
   if(fresh||!memo[k]){
    int top=k?64:32;
    V z[64];
    for(int i=0;i<top;i++)z[i]=W[(i&31)<<1]^((i&32)?D[k]:0);
    memo[k]=1;
    for(int i=1;i<top;i++)for(int j=i+1;j<top;j++)if(j<(i^j)){
      V p=z[i]&z[j];int code=B.solve(p);
      if(code>=0){memo[k]|=1ULL<<(code>>6);continue;}
      if(!fresh)continue;
      Basis nb=B;nb.add(p,id<<6);
      V nd[64]={};for(int v=0;v<id;v++)nd[v]=D[v],nd[v+id]=D[v]^p;
      Solver q(nb,nd,H+1);
      for(int jj=0;jj<n;jj++){
        int u=L[jj];if(k&&u==k)continue;
        q.go(k,id^u,seen,depth+1);
      }
    }
   }
   V T=memo[k]&~1ULL;
   while(T){
    int r=__builtin_ctzll(T);T&=T-1;
    if(r==k)continue;
    for(int jj=0;jj<n;jj++){
      int u=L[jj];if(k&&u==k)continue;
      int h=u^r;int ns=seen_after(k,h,seen);
      if(need(k,h,ns)+depth+1>5)continue;
      go(k,h,ns,depth+1);
    }
   }
  }
 }
};
int main(){
 int n;cin>>n;assert(n==55);
 Basis B;V D[64]={},x;
 for(int i=0;i<10;i++){
  cin>>x;B.add(x,1<<i);
  if(i<6){for(int j=0;j<(1<<i);j++)W[j+(1<<i)]=W[j]^x;}
  else{for(int j=0;j<(1<<(i-6));j++)D[j+(1<<(i-6))]=D[j]^x;}
 }
 Solver S(B,D,0);
 S.go(1,0,0,0);
 for(int i=0;i<=5;i++)cout<<i<<" "<<cnt[i][0]<<" "<<cnt[i][1]<<" "<<cnt[i][2]<<"\n";
}
