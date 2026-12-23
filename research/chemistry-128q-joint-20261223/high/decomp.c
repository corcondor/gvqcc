#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
typedef unsigned long long U;
typedef struct {U k; unsigned x;} KV;
// Input up to 65534 admissible products (dense 40-bit coordinates),
// followed by at most 256 cosets. Search for up to four products.
enum { SZ=1<<22 };
static KV tab[SZ];
static U A[65535], t[256];
static inline KV* get(U k){
    unsigned z=(k*0x9e3779b97f4a7c15ULL)>>(64-22);
    while(tab[z].x && tab[z].k!=k)z=(z+1)&(SZ-1);
    return tab+z;
}
static inline void put(U k,unsigned x){
    *get(k)=(KV){k,x};
}
int main(){
    int n,m,p;
    if(scanf("%d%d%d",&n,&m,&p)!=3||n<1||n>65534||m<1||m>256)return 2;
    for(int i=1;i<=n;i++)if(scanf("%llx",A+i)!=1)return 3;
    for(int i=0;i<m;i++)if(scanf("%llx",t+i)!=1)return 4;
    if(p==3){
        for(int k=0;k<m;k++)for(int i=0;i<=n;i++)put(A[i]^t[k],(k<<16)|(i+1));
        for(int i=1;i<=n;i++)for(int j=0;j<i;j++){
            unsigned u=get(A[i]^A[j])->x;
            if(u){printf("%u %d %d %d\n",u>>16,i,j,(int)(u&65535)-1);return 0;}
        }
        return 1;
    }
    int size=n>1820?1820:n;
    for(int i=1;i<=size;i++)for(int j=0;j<i;j++)put(A[i]^A[j],(i<<16)|j);
    for(int i=1;i<=n;i++)for(int j=0;j<i;j++)for(int k=0;k<m;k++){
        unsigned x=get(A[i]^A[j]^t[k])->x;
        if(x){printf("%d %d %d %d %d\n",k,i,j,x>>16,x&65535);return 0;}
    }
    return 1;
}
