// Incremental suffix elimination. Rows sorted by descending cut time.
#include <cstdint>
#include <cstdio>
#include <vector>
#include <cstdlib>
#include <cassert>
#include <algorithm>
using namespace std;
using U=uint64_t;
static int readint(){int i;if(fread(&i,4,1,stdin)!=1)exit(1);return i;}
int main(){
 int n=readint(), nr=readint(),nt=readint(),sz=n/64;
 vector<U> basis(n*sz), values(nr*sz), row(sz), support(sz);
 vector<int> used(n),time(nr);
 int rank=0;
 for(int i=0;i<nr;i++){
  time[i]=readint();
  if(fread(values.data()+i*sz,8,sz,stdin)!=(size_t)sz) return 2;
 }
 auto add=[&](U *a,bool save){
  for(int j=sz-1;j>=0;j--){
   while(a[j]){
    int k=64*j+63-__builtin_clzll(a[j]);
    U *p=&basis[k*sz];
    if(!used[k]){
     if(save){
      copy(a,a+j+1,p);used[k]=1;rank++;
     }else{
      support[j]=U(1)<<(k%64);
      for(int r=k+1;r<n;r++)if(used[r]){
       U y=0;
       for(int z=j;z<=r/64;z++) y^=basis[r*sz+z]&support[z];
       if(__builtin_parityll(y))support[r/64]|=U(1)<<(r%64);
      }
     }
     return k;
    }
    for(int i=0;i<=j;i++)a[i]^=p[i];
   }
  }return -1;
 };
 int r=0;
 for(int i=0;i<nt;i++){
  int t=readint(), extra=readint();

  while(r<nr && time[r]>=t){add(&values[r*sz],true);r++;}
  vector<int> idx;
  for(int a=0;a<=extra;a++){
   if(fread(row.data(),8,sz,stdin)!=(size_t)sz)return 3;
   if(a<extra){
    int k=add(row.data(),true);
    if(k>=0) idx.push_back(k);
   }
  }
  fill(support.begin(),support.end(),0);
  int pivot=add(row.data(),false);
  for(int k:idx){used[k]=0;rank--;}
  fwrite(support.data(),8,sz,stdout);fflush(stdout);
 }
}
