// Exact matching of the remaining row-constant offsets after four mixed gates.
#include <cstdio>
#include <vector>
#include <algorithm>
#include <cstdint>
#include <random>
#include <array>
using namespace std;
using W=uint32_t;
struct Pair{int a,b;vector<int> v;};
struct Gate{W c; W x[256],y[256];};
int n; W target; vector<Gate> G; vector<Pair> P;
bool prod[256][256];
int loc[256][256];
constexpr int B=65536;
int stamp[B],ii[B],jj[B],m=0; W keys[B];
int main(){
 scanf("%d%u",&n,&target);
 G.resize(n);
 int g[256]={};
 for(int i=0;i<8;i++)scanf("%d",&g[1<<i]);
 for(int i=1;i<256;i++){g[i]=g[i&(i-1)]^g[i&-i];for(int j=0;j<256;j++)prod[i][j]=__builtin_parity(g[i]&j);}
 for(int i=0;i<n;i++){
  int a,b;auto &p=G[i];scanf("%d%d%u",&a,&b,&p.c);
  for(int j=0;j<8;j++)scanf("%u",&p.x[1<<j]);
  for(int j=0;j<8;j++)scanf("%u",&p.y[1<<j]);
  for(int u=1;u<256;u++){p.x[u]=p.x[u&(u-1)]^p.x[u&-u];p.y[u]=p.y[u&(u-1)]^p.y[u&-u];}
  int& j=loc[a][b]; if(!j){P.push_back({a,b,{}});j=P.size();}
  P[j-1].v.push_back(i);
 }
 mt19937 rng(1709);
 shuffle(P.begin(),P.end(),rng);
 long long seen=0,total=0;
 vector<W> val(n);
 for(int i=0;i<(int)P.size();i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++)for(int l=0;l<k;l++){
  int id[4]={i,j,k,l},h[8]={},u[8]={};bool ok=true;
  for(int t=0;t<8;t++){
   int w=(t%2?P[id[t/2]].b:P[id[t/2]].a),v=1<<t;
   while(w){int p=__builtin_ctz(w);if(!h[p]){h[p]=w;u[p]=v;break;}w^=h[p];v^=u[p];}
   if(!w){ok=false;break;}
  }
  if(!ok)continue;
  int s[8]={};
  for(int t=7;t>=0;t--){
   int w=h[t]^(1<<t);while(w){u[t]^=u[__builtin_ctz(w)];w&=w-1;}
   w=u[t];while(w){s[__builtin_ctz(w)]|=1<<t;w&=w-1;}
  }
  seen++; long long z=1;
  for(int a=0;a<4;a++){
   int p=s[2*a],q=s[2*a+1];int ch=prod[p][q];
   for(int r:P[id[a]].v)val[r]=G[r].x[p]^G[r].y[q]^(ch?G[r].c:0);
   z*=P[id[a]].v.size();
  }
  total+=z;
  sort(id,id+4,[](int a,int b){return P[a].v.size()<P[b].v.size();});
  swap(id[1],id[3]);if(P[id[0]].v.size()*P[id[1]].v.size()>P[id[2]].v.size()*P[id[3]].v.size()){swap(id[0],id[2]);swap(id[1],id[3]);}
  m++;
  for(int a:P[id[0]].v)for(int b:P[id[1]].v){
   W w=val[a]^val[b],idx=(w*2654435761U)>>16;
   while(stamp[idx]==m&&keys[idx]!=w)idx=(idx+1)&(B-1);
   stamp[idx]=m;keys[idx]=w;ii[idx]=a;jj[idx]=b;
  }
  for(int a:P[id[2]].v)for(int b:P[id[3]].v){
   W w=target^val[a]^val[b],idx=(w*2654435761U)>>16;
   while(stamp[idx]==m){
    if(keys[idx]==w){printf("%d %d %d %d %lld %lld\n",ii[idx],jj[idx],a,b,seen,total);return 0;}
    idx=(idx+1)&(B-1);
   }
  }
 }
 fprintf(stderr,"No match %lld %lld\n",seen,total);
 return 1;
}
