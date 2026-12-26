#include <cstdint>
#include <cstdio>
#include <vector>
#include <algorithm>
using U=uint64_t;using W=unsigned __int128;
W rw(){U x,y; if(scanf("%lx%lx",&x,&y)!=2)__builtin_trap();return ((W)y<<64)|x;}
int n,J,g,m,cap,N;
W adj[64],c0[64],act[64][8],grp[60],full,always;
unsigned par(W x){return __builtin_parityll((U)x)^__builtin_parityll((U)(x>>64));}
int pop(W x){return __builtin_popcountll((U)x)+__builtin_popcountll((U)(x>>64));}
W bit(W x){return x&-x;}
U piv[64];
bool add(U x){
 while(x>1){
  int j=63-__builtin_clzll(x);
  if(piv[j])x^=piv[j];else{piv[j]=x;return true;}
 }
 return x==0;
}
bool eq(W q,U rhs){
 for(int i=0;i<n+J;i++)rhs^=(U)par(c0[i]&q)<<(i+1);
 return add(rhs);
}
W maskzero[8];
W subset(U j){W h=0;for(;j;j&=j-1)h^=adj[__builtin_ctzll(j)];return h;}
int main(){
 if(scanf("%d%d%d%d%d%d",&n,&J,&g,&m,&cap,&N)!=6 || m>8 || n+J>=54)return 2;
 full=((W)1<<N)-1;always=full;
 for(int i=0;i<J;i++)adj[i]=c0[n+i]=rw();
 for(int i=0;i<g;i++)grp[i]=rw();
 for(int i=0;i<n;i++){c0[i]=rw();for(int l=0;l<m;l++){act[i][l]=rw();always&=~act[i][l];}}

 U seed=128113;
 if(scanf("%lu",&seed)!=1)seed=128113;
 U rng=seed;
 auto rnd=[&](){rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;return U(rng&((1ULL<<J)-1));};
 U base;scanf("%lu",&base);for(int iter=0;iter<62000;iter++){
  U a=base?base:rnd(),b=rnd();if(!a||!b||a==b)continue;
  if(a>b)std::swap(a,b);
  if((a^b)<b)b^=a;
  if(a>b)std::swap(a,b);
  if((a^b)<b)b^=a;
  std::fill_n(piv,64,0);
  add(1ULL<<(n+1+63-__builtin_clzll(a)));
  add(1ULL<<(n+1+63-__builtin_clzll(b)));
  bool ok=true;
  W x=subset(a),y=subset(b);
  for(int i=0;i<g&&ok;i++){
   W h=grp[i]&always, base=0;
   for(int t=0;t<4;t++){
    W z=h&(t&1?x:~x)&(t&2?y:~y);
    if(!z)continue;
    W v=bit(z);base|=v;
    for(z^=v;z;z&=z-1)if(!eq(v^bit(z),0)){ok=false;break;}
   }
   if(pop(base)==4&&!eq(base,1))ok=false;
  }
  if(!ok)continue;
  U v[64]; int rk=0;
  for(int i=0;i<=n+J;i++)if(!i||!piv[i]){
   U w=1ULL<<i;
   for(int j=i+1;j<=n+J;j++)if(piv[j]&&__builtin_parityll(piv[j]&w))w^=1ULL<<j;
   v[rk++]=w>>1;
  }
  W delta[64][10]={};for(int i=0;i<rk;i++)for(U z=v[i];z;z&=z-1){
   int j=__builtin_ctzll(z);delta[i][0]^=c0[j];
   for(int l=0;l<m;l++)delta[i][l+1]^=act[j][l];
  }
  W C=0,r[8]={};U w=0;
  for(U id=0;id<(1ULL<<(rk-1));id++){
   int j=id?1+__builtin_ctzll(id):0;C^=delta[j][0];w^=v[j];W f=0;
   for(int l=0;l<m;l++)f|=(r[l]^=delta[j][l+1]);
   int wm=pop(f);if(wm<cap||!(w&((1<<n)-1)))continue;
   W need=full^f;bool good=true;int cost=0;
   for(int i=0;i<g;i++){
    W G=grp[i]&need;if(!G)continue;
    W q=G&(C^(x&y)),A=x&G,B=y&G;
    if(q&&q!=G&&q!=A&&q!=B&&q!=(A^B)&&(q^G)!=A&&(q^G)!=B&&(q^G)!=(A^B)){good=false;break;}
    if(!A||A==G)cost+=(!B||B==G)?1:2;
    else if(!B||B==G||B==A||(B^G)==A)cost+=2;
    else cost+=3;
   }
   if(good&&cost<=69)printf("%d %x %lx %lx %lx %d\n",wm,(unsigned)(w&((1<<n)-1)),a,b,(U)(w>>n),cost);
  }
 }
}
