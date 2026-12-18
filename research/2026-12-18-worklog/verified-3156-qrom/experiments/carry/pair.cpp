#include<bits/stdc++.h>
using namespace std;using U=unsigned long long;
const int N=10240,W=N/64;
struct Block{U* p=nullptr;int filled=0;};
Block B[N/4];int rank_=0;
bool add(U* x,bool insert){
 for(int j=0;j<W;j++)while(x[j]){
   int p=64*j+__builtin_ctzll(x[j]),k=p>>2,l=1<<(p&3);
   auto &b=B[k];int w=W-j;
   if(!(b.filled&l)){
     if(!insert)return false;
     if(!b.p)b.p=(U*)calloc(16*w,8);
     b.filled|=l;
     for(int u=0;u<16;u++)if((u&~b.filled)==0&&(u&l)){
        U*a=b.p+w*u,*z=b.p+w*(u^l);
        for(int i=0;i<w;i++)a[i]=z[i]^x[i+j];
     }
     rank_++;
     return false;
   }
   int u=(x[j]>>(p&60))&b.filled;
   U*z=b.p+w*u;
   for(int i=0;i<w;i++)x[j+i]^=z[i];
  }
 return true;
}
int main(int argc,char**argv){
 int data[4],last=52000;U x[W];bool paid=argc>1;
 while(fread(data,4,4,stdin)){
  int pc=data[0],b=data[3];
  assert(fread(x,8,W,stdin)==W);
  if(b==-5){for(auto&z:B){free(z.p);z=Block();}rank_=0;continue;}
  if(b==-2&&!paid)continue;
  bool found=add(x,b<0);
  if(b>=0)cout<<data[1]<<" "<<pc<<" b"<<b<<" "<<rank_<<" "<<found<<endl;
 }
}
