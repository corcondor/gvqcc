#include<bits/stdc++.h>
using namespace std;
using U=uint64_t; using W=__uint128_t;
struct V{
 U v[4]={};
 void get(){for(auto&t:v)cin>>t;}
 int lo()const{for(int i=0;i<4;i++)if(v[i])return 64*i+__builtin_ctzll(v[i]);return -1;}
 V& operator^=(const V &u){for(int i=0;i<4;i++)v[i]^=u.v[i];return *this;}
 V operator^(const V &u)const{V x=*this;return x^=u;}
 V operator&(const V &u)const{V x;for(int i=0;i<4;i++)x.v[i]=v[i]&u.v[i];return x;}
 V operator~()const{V x;for(int i=0;i<4;i++)x.v[i]=~v[i];return x;}
 bool on(int i)const{return (v[i>>6]>>(i&63))&1;}
 void set(int i){v[i>>6]|=U(1)<<(i&63);}
 bool dot(const V &u)const{U x=0;for(int i=0;i<4;i++)x^=v[i]&u.v[i];return __builtin_parityll(x);}
};
struct B{
 V r[256];int rk=0;
 void add(V x){for(int i;(i=x.lo())>=0;){if(!r[i].v[i>>6]){r[i]=x;rk++;return;}x^=r[i];}}
 vector<V> null(int n){
  vector<V>out;
  for(int i=0;i<n;i++)if(!r[i].v[i>>6]){V x;x.set(i);for(int j=i-1;j>=0;j--)if(x.dot(r[j]))x.set(j);out.push_back(x);}return out;
 }
};
struct Pre{
 vector<V> z;
 vector<array<U,24>> memo;
 vector<char> flag;
};
int k,n,m,q,a,b,c,X[16];
V w[1219],R[24];W A[130][16];
long long frames,fast,slow,zero;
int lo(W u){return U(u)?__builtin_ctzll(U(u)):64+__builtin_ctzll(U(u>>64));}
int id(int x,int y){return x+16*y;}
int main(int argc,char**argv){
 cin>>k>>n>>m>>q>>a>>b>>c;
 for(int i=0;i<q;i++)cin>>X[i];X[q]=a;X[q+1]=b;
 for(int i=0;i<m;i++)R[i].get();
 for(int i=0;i<1219;i++){
  w[i].get();
  for(int j=0;j<n;j++)if(w[i].on(j*2)&&w[i].on(j*2+1))A[j][i%16]|=W(1)<<(i/16);
 }
 if(argc>=2){
  for(int i=0;i<80;i++){V v;v.set(i);B B;B.add(v);auto K=B.null(80);assert(K.size()==79);}
 }
 map<pair<int,int>,int>miss;
 map<int,int>pool;
 vector<array<int,4>> failing;
 vector<vector<pair<int,int>>> es(n);vector<unordered_map<int,Pre>> caches(n);for(int i=0;i<n;i++){
  vector<pair<int,int>>edges;
  for(int t=0;t<q;t++)for(int l=0;l<t;l++){
   int x=X[t],y=X[l];
   if(A[i][x]&A[i][y]){edges.emplace_back(x,y);break;}
  }
  es[i]=edges;
 }
 auto check=[&](int i,int j,int h,int quota){
   auto &edges=es[i];auto &cache=caches[i];
   frames++;
   int mask=0;
   W Us[16]={};for(int x=0;x<16;x++)Us[x]=A[i][x]&~(A[j][x]|A[h][x]);
   for(int t=0;t<(int)edges.size();t++){
    auto [x,y]=edges[t];if(Us[x]&Us[y])mask|=1<<t;
   }
   if(quota>0&&(i>=n-2||__builtin_popcount(mask)+quota-1<edges.size()))return true;
   auto [it,fresh]=cache.try_emplace(mask);
   auto &p=it->second;
   if(fresh){
    B B;
    for(int t:{i})for(int u:{2*t,2*t+1}){V v;v.set(u);B.add(v);}
    for(int t=0;t<(int)edges.size();t++)if(mask>>t&1){
     auto [x,y]=edges[t];V g=w[x]^w[y];for(int t=0;t<m;t++)B.add(g&R[t]);
    }
    p.z=B.null(2*n);
    if(p.z.size()<=64&&(quota>0||__builtin_popcount(mask)+1>=edges.size())){p.memo.resize(1219);p.flag.resize(1219);}
   }
   int d=p.z.size(),dim=0;
   if(p.memo.size()){
    fast++;
    U mat[64]={};
    auto row=[&](int x)->array<U,24>&{
     if(!p.flag[x]){
      for(int t=0;t<m;t++){
       V r=w[x]&R[t];U z=0;for(int s=0;s<d;s++)if(r.dot(p.z[s]))z|=U(1)<<s;p.memo[x][t]=z;
      }p.flag[x]=1;
     }
     return p.memo[x];
    };
    int src=-1;
    auto add=[&](U v){while(v){int a=__builtin_ctzll(v);if(!mat[a]){mat[a]=v;dim++;return;}v^=mat[a];}};
    for(int t:{j,h})if(t<n)for(int u:{2*t,2*t+1}){U v=0;for(int s=0;s<d;s++)if(p.z[s].on(u))v|=U(1)<<s;add(v);}
    for(int l=0;l<q+2&&dim<d;l++){
     int x=X[(l+q+1)%(q+2)];for(W u=Us[x];u&&dim<d;u&=u-1){
      int a=id(x,lo(u));if(src<0){src=a;continue;}
      auto &L=row(a),&D=row(src);
      for(int t=0;t<m;t++)add(L[t]^D[t]);
     }
    }
    dim=d-dim;
   }else{
    slow++;B B;
    for(int t:{i,j,h})if(t<n)for(int u:{2*t,2*t+1}){V v;v.set(u);B.add(v);}
    int src=-1;
    for(int l=0;l<q+2&&B.rk<2*n;l++){
     int x=X[(l+q+1)%(q+2)];for(W u=Us[x];u&&B.rk<2*n;u&=u-1){
      int a=id(x,lo(u));if(src<0){src=a;continue;}
      V f=w[a]^w[src];for(int t=0;t<m;t++)B.add(f&R[t]);
     }
    }
    dim=2*n-B.rk;
   }

   return dim>0;
 };
 for(int i=0;i<n;i++){
   auto scan=[&](int i,int j,int h){
    for(int qt:{1,2,0}){
     if(!check(i,j,h,qt))return;
     if(j<n&&!check(j,i,h,qt))return;
     if(h<n&&!check(h,i,j,qt))return;
    }
    cout<<i<<' '<<j<<' '<<h<<endl;
   };
   scan(i,n,n);
   for(int j=i+1;j<n;j++){
    scan(i,j,n);
    for(int h=j+1;h<n;h++)scan(i,j,h);
   }
   if(i%20==0)cerr<<"i="<<i<<" ms="<<1e3*clock()/CLOCKS_PER_SEC<<" fast="<<fast<<" slow="<<slow<<endl;
 }
 cerr<<k<<" n="<<n<<" total="<<frames<<" fast="<<fast<<" slow="<<slow<<endl;
}
