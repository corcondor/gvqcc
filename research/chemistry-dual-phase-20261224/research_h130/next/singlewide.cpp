// Bank 1, 126 complete and 107 short rows. The latter form 34 groups.
// Fix dA to p2 plus the first mixed product; only two groups vary.
// Sample A0 across groups. For each non-base point impose
// dC = (dA + A0)*dB + B0*dA, linear in dB, dC and the two relevant B0.
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cassert>
using W=unsigned __int128;
using U=uint64_t;
W rw(){U x,y;assert(scanf("%lx%lx",&x,&y)==2);return ((W)y<<64)|x;}
int pop(W x){return __builtin_popcountll(x)+__builtin_popcountll(x>>64);}
int bit(W x){return U(x)?__builtin_ctzll(x):64+__builtin_ctzll(x>>64);}
U seed;
U rng(){seed^=seed<<13;seed^=seed>>7;seed^=seed<<17;return seed;}
W r[34][2][8],piv[130];
int lead(W t){return t>>64 ? 127-__builtin_clzll(U(t>>64)) : 63-__builtin_clzll(U(t));}
int main(){
 int n,J,g,m,cap,N;
 assert(scanf("%d%d%d%d%d%d",&n,&J,&g,&m,&cap,&N)==6);
 if(n<1 || n>2 || g!=34 || N!=107 || J>62) return 1;
 W B[64],G[40],V[3];
 for(int i=0;i<J;i++)B[i]=rw();
 for(int i=0;i<g;i++)G[i]=rw();
 for(int i=0;i<n;i++)V[i]=rw();
 U a;assert(scanf("%lu%lu",&seed,&a)==2);
 W A=0;
 for(int i=0;i<J;i++)if(a>>i&1)A^=B[i];
 int k=J*2,loc[40]={},len[40]={};
 for(int i=0;i<g;i++){
    W first=G[i]&-G[i], delta=G[i]&(A^-bool(A&first));
    if(delta)loc[i]=++k;
 }
 if(k>127)return 1;
 int passed=0;
 for(int out=1;out<(1<<n);out++){
  W C=0;for(int i=0;i<n;i++)if(out>>i&1)C^=V[i];
  for(int i=0;i<g;i++){
    W first=G[i]&-G[i];int j=0;
    for(W s=G[i]^first;s;s&=s-1){
      W w=(s&-s)|first;
      U base=0;for(int z=0;z<J;z++)base|=U(pop(w&B[z])&1)<<z;
      W x=(W(base)<<(J+1)) | (pop(w&C)&1);
      bool da=pop(w&A)&1;if(da)x|=W(1)<<loc[i];
      for(int y=0;y<2;y++)r[i][y][j]=x^((y^da)?base<<1:0);
      j++;
    }
    len[i]=j;
  }
  for(int t=0;t<(J<=30?170000:35000);t++){
    for(int j=0;j<=k;j++)piv[j]=0;
    U trial=rng();
    bool ok=true;
    for(int i=0;i<g&&ok;i++){
      W*hh=r[i][trial>>i&1];
      for(int j=0;j<len[i];j++){
        W x=hh[j];while(x>1){int z=lead(x);if(piv[z])x^=piv[z];else{piv[z]=x;x=0;break;}}
        if(x==1){ok=false;break;}
      }
    }
    if(!ok)continue;
    W s=1;
    for(int j=1;j<=k;j++)s|=W(piv[j]?(pop(s&piv[j])&1):rng()&1)<<j;
    U b=(s>>1)&((1ULL<<J)-1),z=(s>>(J+1))&((1ULL<<J)-1);
    if(!b||b==a)continue;
    W Y=0;for(int j=0;j<J;j++)if(b>>j&1)Y^=B[j];
    int cost=0;for(int i=0;i<g;i++){
       W h=G[i],u=h&(A^-bool(A&h&-h)),v=h&(Y^-bool(Y&h&-h));
       cost+=!u&&!v?1:!u||!v||u==v?2:3;
    }
    printf("0 %x %lx %lx %lx %d\n",out,a,b,z,cost);if(++passed>400)return 0;
  }
 }
}
