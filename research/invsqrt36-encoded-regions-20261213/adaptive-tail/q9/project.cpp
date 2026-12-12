#include <algorithm>
#include <cstdio>
#include <cstdint>
#include <vector>
#include <cassert>
using namespace std;
using U=uint64_t;using R=vector<U>;
int main(){
 int n,k,e;assert(fread(&n,4,1,stdin)&&fread(&k,4,1,stdin)&&fread(&e,4,1,stdin));assert(n%64==0);
 int m=n/64;vector<R> A(k+e,R(m));for(auto &v:A)assert(fread(v.data(),8,m,stdin)==m);
 int l=0;
 auto add=[&](R &a,const R&b,int w){for(int t=w;t<m;t++)a[t]^=b[t];};
 vector<R> table(256,R(m));vector<int> pivots;
 for(int j=0;j<n&&l<k;j+=8){
   int w=j/64,q=j%64,mask=0,start=l;
   auto val=[&](int i){return int((A[i][w]>>q)&255);};
   for(int i=l;i<k && mask!=255;i++){
    if(!val(i))continue;
    for(int t=start;t<l;t++)if(val(i)&(1<<(pivots[t]-j)))add(A[i],A[t],w);
    if(!val(i))continue;int p=__builtin_ctz(val(i));mask|=1<<p;
    for(int t=start;t<l;t++)if(val(t)&(1<<p))add(A[t],A[i],w);
    swap(A[l++],A[i]);pivots.push_back(j+p);
   }
   int used=0;
   for(int t=start;t<l;t++){
    int p=1<<(pivots[t]-j);
    for(int u=used;;u=(u-1)&used){
     for(int h=w;h<m;h++)table[u|p][h]=table[u][h]^A[t][h];
     if(!u)break;
    }
    used|=p;
   }
   for(int i=l;i<k+e;i++)if(int z=val(i)&mask)add(A[i],table[z],w);
 }
 fwrite(&l,4,1,stdout);for(int i=k;i<k+e;i++)fwrite(A[i].data(),8,m,stdout);}
