#include <cstdint>
#include <cstdio>
#include <vector>
#include <algorithm>
using U=uint64_t;using W=unsigned __int128;
W rw(){U x,y; if(scanf("%llx%llx",&x,&y)!=2)__builtin_trap();return ((W)y<<64)|x;}
int n,J,g,m,cap,N;
W adj[64],c0[64],act[64][24],grp[60],full,always;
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
W subset(U j){W h=0;for(;j;j&=j-1)h^=adj[__builtin_ctzll(j)];return h;}
int main(){
 if(scanf("%d%d%d%d%d%d",&n,&J,&g,&m,&cap,&N)!=6 || m>24 || n+J>=58)return 2;
 full=((W)1<<N)-1;always=full;
 for(int i=0;i<J;i++)adj[i]=c0[n+i]=rw();
 for(int i=0;i<g;i++)grp[i]=rw();
 for(int i=0;i<n;i++){c0[i]=rw();for(int l=0;l<m;l++){act[i][l]=rw();always&=~act[i][l];}}

 U seed=128113;
 if(scanf("%llu",&seed)!=1)seed=128113;
 U rng=seed;
 auto rnd64=[&](){rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;return rng;};
 auto rnd=[&](){return U(rnd64()&((1ULL<<J)-1));};
 U base=0;if(scanf("%llu",&base)!=1)base=0;
 int max_cost=73, printed=0;
 for(int iter=0;iter<220000 && printed<25000;iter++){
  U a=base?base:rnd(),b=rnd();
  if(iter==0 && !base){a=0;b=0;}
  else if(iter<40 && !base && J>0){a=0;b=rnd();}
  else if(a==b && a!=0)continue;
  if(a>b)std::swap(a,b);
  if(a && (a^b)<b)b^=a;
  if(a>b)std::swap(a,b);
  if(a && (a^b)<b)b^=a;
  std::fill_n(piv,64,0);
  if(a)add(1ULL<<(n+1+63-__builtin_clzll(a)));
  if(b)add(1ULL<<(n+1+63-__builtin_clzll(b)));
  bool ok=true;
  W x=subset(a),y=subset(b);
  for(int i=0;i<g&&ok;i++){
   W h=grp[i]&always, bs0=0;
   for(int t=0;t<4;t++){
    W z=h&(t&1?x:~x)&(t&2?y:~y);
    if(!z)continue;
    W v=bit(z);bs0|=v;
    for(z^=v;z;z&=z-1)if(!eq(v^bit(z),0)){ok=false;break;}
   }
   if(pop(bs0)==4&&!eq(bs0,1))ok=false;
  }
  if(!ok)continue;
  U v[64]; int rk=0;
  for(int i=0;i<=n+J;i++)if(!i||!piv[i]){
   U w=1ULL<<i;
   for(int j=i+1;j<=n+J;j++)if(piv[j]&&__builtin_parityll(piv[j]&w))w^=1ULL<<j;
   v[rk++]=w>>1;
  }
  W delta[64][26]={};
  for(int i=0;i<rk;i++)for(U z=v[i];z;z&=z-1){
   int j=__builtin_ctzll(z);delta[i][0]^=c0[j];
   if(j<n)for(int l=0;l<m;l++)delta[i][l+1]^=act[j][l];
  }
  auto check_cand=[&](W C, W f, U w){
   int wm=pop(f);
   if(wm<cap||!(w&((1ULL<<n)-1)))return;
   W need=full^f;bool good=true;int cost=0;
   for(int i=0;i<g;i++){
    W G=grp[i]&need;if(!G)continue;
    W q=G&(C^(x&y)),A=x&G,B=y&G;
    if(q&&q!=G&&q!=A&&q!=B&&q!=(A^B)&&(q^G)!=A&&(q^G)!=B&&(q^G)!=(A^B)){good=false;break;}
    if(!A||A==G)cost+=(!B||B==G)?1:2;
    else if(!B||B==G||B==A||(B^G)==A)cost+=2;
    else cost+=3;
   }
   if(good&&cost<=max_cost){
    printf("%d %x %llx %llx %llx %d\n",wm,(unsigned)(w&((1ULL<<n)-1)),a,b,(U)(w>>n),cost);
    printed++;
   }
  };
  if(rk-1<=10){
   W C=0,r[24]={};U w=0;
   for(U id=0;id<(1ULL<<(rk-1));id++){
    int j=id?1+__builtin_ctzll(id):0;C^=delta[j][0];w^=v[j];W f=0;
    for(int l=0;l<m;l++)f|=(r[l]^=delta[j][l+1]);
    check_cand(C,f,w);
   }
  } else {
   for(int s=0;s<512 && printed<25000;s++){
    W C=delta[0][0],f=0;U w=v[0];
    W r[24];for(int l=0;l<m;l++)r[l]=delta[0][l+1];
    U pick=rnd64();
    for(int j=1;j<rk;j++)if((pick>>((j-1)&63))&1){
     C^=delta[j][0];w^=v[j];
     for(int l=0;l<m;l++)r[l]^=delta[j][l+1];
    }
    for(int l=0;l<m;l++)f|=r[l];
    check_cand(C,f,w);
   }
  }
 }
}
