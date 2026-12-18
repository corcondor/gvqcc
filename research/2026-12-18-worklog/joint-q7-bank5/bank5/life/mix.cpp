#include<bits/stdc++.h>
using namespace std;using U=uint64_t;int lo(U s){return __builtin_ctzll(s);}
struct col {
 U v=0,t=0; col &operator^=(col z){v^=z.v;t^=z.t;return *this;}
};
struct rec{col a;U vec;};
int main(int argc,char**argv){
 int n,d,m;U v0;cin>>n>>d>>m>>v0;
 col Q[36][36]={},A[36][64]={},V[64]={},rhs{};
 auto get=[](col &c){cin>>c.v>>c.t;};get(rhs);
 for(int j=0;j<n;j++){
  for(int i=0;i<=j;i++){get(Q[j][i]);Q[i][j]=Q[j][i];}
  for(int i=0;i<m;i++)get(A[j][i]);
 }
 for(int i=0;i<m;i++)get(V[i]);
 U maxn=stoull(argv[1]),limit=0,good=0,rank[64]={};rank[lo(v0)]=v0;int rk=1;
 U all=0;mt19937_64 rng(444);
 for(U idx=1;idx<=maxn&&idx<(1ULL<<n);idx++){
  U to=rng()&((1ULL<<n)-1);for(U z=to^all;z;z&=z-1){int j=lo(z);all^=1ULL<<j;
  for(int i=0;i<m;i++)V[i]^=A[j][i];
  rhs^=Q[j][j];for(U r=all&~(1ULL<<j);r;r&=r-1)rhs^=Q[j][lo(r)];
  }U h=all;while(h&&rank[lo(h)])h^=rank[lo(h)];if(!h)continue;
  rec b[64],N[64];U occ=0;int n0=0;
  for(int i=0;i<m;i++){
   col v=V[i];U s=1ULL<<i;
   while(v.v){int a=lo(v.v);if(!(occ>>a&1)){b[a]={v,s};occ|=1ULL<<a;break;}v^=b[a].a;s^=b[a].vec;}
   if(!v.v)N[n0++]={v,s};
  }
  col v=rhs;U s=0;
  while(v.v){int a=lo(v.v);if(!(occ>>a&1))break;v^=b[a].a;s^=b[a].vec;}
  if(v.v)continue;
  good++;
  for(U k=0;k<(1ULL<<n0);k++){
   if(k){v^=N[lo(k)].a;s^=N[lo(k)].vec;}
   if(((v.t&(v.t>>16))^(v.t>>32))&65535)continue;
   rank[lo(h)]=h;rk++;
   cout<<all<<' '<<s<<' '<<idx<<endl;break;
  }
  if(rk==n){limit=idx;break;}
 }
 cerr<<"rank="<<rk<<" lin="<<good<<" exit="<<limit<<" sec="<<double(clock())/CLOCKS_PER_SEC<<endl;
}
