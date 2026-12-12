#include<bits/stdc++.h>
using namespace std;
using U=uint64_t;
U L[64],D[128],R[64]; constexpr int M=2048;
int pop(U x){return __builtin_popcountll(x);}
int low(int x){return __builtin_ctz(x);}
U sh(U x,int v){while(v){int j=low(v),d=1<<j;U m=L[d];x=((x&m)>>d)|((x&~m)<<d);v&=v-1;}return x;}
int center(U f){int c=0;for(int i=1;i<64;i*=2)if(pop(f&L[i])&1)c+=i;return c;}
U hashfun(U x){
 // odd weights, reduced to 0..15
 U h=0;
 for(int j=0;j<64;j++){
  int p=pop(x^L[j]);h+=R[min(p,64-p)];
 }
 return h;
}
vector<pair<U,int>> ht[4096];
U C[128][64];
void colors(U f,U* c,U check=0){
 U raw[64];for(int i=0;i<64;i++){U d=f^sh(f,i);if(d&1)d=~d;raw[i]=R[pop(d)];}
 if(check){U h=raw[0];for(int k=0;k<64;k++)h+=raw[k]*raw[k];if(h!=check){c[0]=h;return;}}
 for(int i=0;i<64;i++){U h=raw[i];for(int k=0;k<64;k++)h+=raw[k]*raw[k^i];c[i]=h;}
}
int cnt=0;
array<int,64> src,dst;
void biject(int n,int d,U f,U t,U *c,U *g,U placed,U mapped,int off){
 if(n==64){
  int k=center(D[d]);U a[5]={},df=0;
  for(int i=0;i<64;i++){
   int b=src[i]^off,e=dst[i]^k;
   for(int j=0;j<5;j++) a[j]|=((g[j]>>b)&1)<<e;
   df|=((f>>src[i])&1)<<e;
  }
  printf("%d",d);
  for(auto u:a) printf(" %lu",u);
  puts("");fflush(stdout);cnt++;
  return;
 }
 int p=-1,best=65;
 for(int i=1;i<64;i++)if(!(placed>>i&1)){
  int h=0;for(int j=1;j<64;j++)h+=int(C[d][j]==c[i]&&!(mapped>>j&1));if(h<best)p=i,best=h;
  if(best<=1)break;
 }
 for(int j=1;j<64;j++)if(C[d][j]==c[p]&&!(mapped>>j&1)){
  U e=placed,h=mapped;bool ok=1;
  int s=(f>>p)^(t>>j);
  for(int i=0;i<n;i++){
   int r=src[i]^p,u=dst[i]^j;
   if(c[r]!=C[d][u]||(((f>>r)^(t>>u)^s^(f>>src[i])^(t>>dst[i]))&1)){ok=0;break;}
   src[n+i]=r;dst[n+i]=u;e|=1ul<<r;h|=1ul<<u;
  }
  if(ok)biject(n*2,d,f,t,c,g,e,h,off);
 }
}
long long tried=0,match=0;
void check(U f,U *g){
 tried++;
 U h=hashfun(f);
 for(auto [k,d]:ht[h&4095])if(h==k){
  match++;
  U c[64];int o=center(f);U z=sh(f,o);z^=-(z&1);
  colors(z,c,C[d][0]);
  if(c[0]!=C[d][0])continue;
  U v=sh(D[d],center(D[d]));v^=-(v&1);
  biject(1,d,z,v,c,g,1,1,o);
 }
}
struct Tr{
 array<int,11>b;
 int operator()(int x)const{int y=x&M;x&=M-1;while(x){int i=low(x);y^=b[i];x^=1<<i;}return y;}
};
U g[6];
int P[5],Q[5],path[5]; 
int canon(int p,int a,int b){
 if(p==2)a&=~63,b&=~63;
 if(p!=1){
 int m=min({a,b,a^b}),l=max({a,b,a^b});return (m<<10)|(m^l);
 }
 a&=~63;a=min(a,a^(b&~63));return (a<<10)|b;
}
int trpair(int p,int m,const Tr& t){
 int a=t(m>>10)&(M-1),b=t(m&1023)&(M-1);
 return canon(p,a,b);
}
int comb(int a,int b,int v){return (v&1?a:0)^(v&2?b:0);}
vector<Tr> extend(int i,int x,int p,int a,int b,vector<Tr>& aut){
 vector<Tr>na;
 for(auto &t:aut){
  int u=t(a),v=t(b);
  for(int h=1;h<=3;h++)for(int k=1;k<=3;k++)if(h!=k){
   int hp=comb(a,b,h),kp=comb(a,b,k);
   if((p? ((u^hp)&(M-64)):((u^hp)&(M-1))) || (p==2? ((v^kp)&(M-64)):((v^kp)&(M-1))))continue;
   for(int m=0;m<(1<<p);m++){
    Tr w=t;
    if(p)w.b[x]^=((u^hp)&(M-1))^((m&1)?M:0);
    if(p==2)w.b[x+1]^=((v^kp)&(M-1))^((m&2)?M:0);
    int s=(w(a)&M)>0,r=(w(b)&M)>0;
    assert(w(a)==(hp^(s*M))&&w(b)==(kp^(r*M)));
    w.b[6+i]=(1<<(6+i))^comb(a,b,h&k)^(r?hp:0)^(s?kp:0)^((s&r)?M:0);
    na.push_back(w);
   }
  }
 }
 assert(!na.empty());return na;
}
U eval(int v){U val=L[v&63];v>>=6;for(int i=0;v;i++,v>>=1)if(v&1)val^=g[i];return val;}
long long hist[6];
void rec(int i,int x,vector<Tr>& aut){
 hist[i]++;
 bool used[1024]={}; used[0]=true;
 int vs[1024]={};
 for(int j=0;j<i;j++){
  for(int k=0;k<(1<<(2*j));k++){
   int u=vs[k];int t=1<<(2*j);
   used[vs[k+t]=u^P[j]]=true;used[vs[k+2*t]=u^Q[j]]=true;used[vs[k+3*t]=u^P[j]^Q[j]]=true;
  }
 }
 auto handle=[&](int p,int a,int b){
   int c=canon(p,a,b);
   if(c!=(a<<10|b))return;
   for(auto&t:aut)if(trpair(p,c,t)<c)return;
   if(p>=1)a|=1<<x;
   if(p==2)b|=2<<x;
   P[i]=a;Q[i]=b;g[i]=eval(a)&eval(b);
   if(i==4){
     U f=g[4];check(f,g);
     for(int j=1;j<16;j++){
      f^=g[low(j)];check(f,g);
     }
   }else{
     auto na=extend(i,x,p,a,b,aut);
     rec(i+1,x+p,na);
   }
 };
 int p=path[i];
 if(p==2){
  for(int a=0;a<1<<i;a++)for(int b=a;b<1<<i;b++)handle(2,a<<6,b<<6);
 }else{
 vector<int> opts;for(int j=0;j<1<<i;j++)for(int k=0;k<1<<x;k++)if(!used[j<<6|k])opts.push_back(j<<6|k);
 if(p==1){for(auto b:opts)for(int j=0;j<1<<i;j++)handle(1,j<<6,b);}
 else for(auto a:opts)for(auto b:opts)if(a<b&&!used[a^b])handle(0,a,b);
 }
}
int main(int argc,char**argv){
 ios::sync_with_stdio(false);cin.tie(0);
 mt19937_64 gen(9041321);for(int j=0;j<64;j++){R[j]=gen();for(int m=0;m<64;m++)L[j]|=U(pop(m&j)&1)<<m;}
 for(int d=1;d<128;d++){cin>>D[d];U h=hashfun(D[d]);ht[h&4095].push_back({h,d});colors(sh(D[d],center(D[d])),C[d]);}
 vector<Tr> aut(1);for(int i=0;i<11;i++)aut[0].b[i]=1<<i;
 for(int b=1;b<argc;b++){
  for(int j=0;j<5;j++)path[j]=argv[b][j]-'0';
  memset(hist,0,sizeof hist);match=0;tried=0;
  rec(0,0,aut);
  cerr<<argv[b]<<" "; for(auto i:hist)cerr<<i<<" ";cerr<<" tried="<<tried<<" match="<<match<<" found="<<cnt<<" time="<<double(clock())/CLOCKS_PER_SEC<<endl;
 }
}
