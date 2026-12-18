#include<bits/stdc++.h>
using namespace std;
const int W=66,N=W*64,S=10;
using U=unsigned long long;
using V=array<U,W>;using R=array<U,S>;
V y,one,B[N],L[13];
V ax(V x,V a){for(int j=0;j<W;j++)x[j]^=a[j];return x;}
V operator&(V const&x,V const&a){V z;for(int j=0;j<W;j++)z[j]=x[j]&a[j];return z;}
R M[W*8][256];
int main(){
 FILE*f=fopen("second.bin","rb");
 assert(fread(&y,sizeof(V),1,f)==1);
 assert(fread(&one,sizeof(V),1,f)==1);
 assert(fread(B,sizeof(V),N,f)==N);
 assert(fread(L,sizeof(V),13,f)==13);
 int rank=0;
 auto project=[](const V& x){
   R z{};
   auto v=(const unsigned char*)&x;
   for(int j=0;j<W*8;j++){auto&u=M[j][v[j]];for(int k=0;k<S;k++)z[k]^=u[k];}
   return z;
 };
 for(int i=0;i<N;i++){
   R u{};
   if(!((B[i][i/64]>>(i&63))&1)) {u[rank/64]|=1ull<<(rank%64);rank++;}
   else u=project(B[i]);
   for(int v=0;v<1<<(i%8);v++){
     auto&dst=M[i/8][v+(1<<(i%8))], &src=M[i/8][v];
     for(int j=0;j<S;j++)dst[j]=src[j]^u[j];
   }
 }
 cerr<<"dimension "<<rank<<" clock "<<clock()/1e6<<endl;
 R goal=project(y);int forms[13],tested=0,win=0,lo=999,hi=0;
 while(cin>>forms[0]){
  int piv=0;
  for(int i=0;i<7;i++){if(i)cin>>forms[i];piv|=1<<(31-__builtin_clz(forms[i]));}
  int pos=7;for(int i=0;i<13;i++)if(!((piv>>i)&1))forms[pos++]=1<<i;
  V Q[13]{};
  for(int i=0;i<13;i++)for(int j=0;j<13;j++)if(forms[i]>>j&1)Q[i]=ax(Q[i],L[j]);
  R Z[S*64]{};
  int rk=0;
  auto add=[&](R x,bool insert=true){
    for(int k=0;k<S;k++)while(x[k]){
      int v=k*64+__builtin_ctzll(x[k]);
      if(!Z[v][k]){if(insert){Z[v]=x;rk++;}return false;}
      for(int j=k;j<S;j++)x[j]^=Z[v][j];
    }
    return true;
  };
  for(int m=0;m<128;m++)if(__builtin_popcount(m)>=5){
   V x=one;
   for(int j=0;j<7;j++)if((m>>j)&1)x=x&Q[j];
   int d=__builtin_popcount(m);
   if(d==7)add(project(x));
   for(int j=7;j<13;j++){
    V t=x&Q[j];
    if(d>=6)add(project(t));
    else for(int k=7;k<j;k++)add(project(t&Q[k]));
   }
  }
  lo=min(lo,rk);hi=max(hi,rk);
  if(add(goal,false)){win++;for(int j=0;j<7;j++)cout<<forms[j]<<" ";cout<<endl;}
  tested++;
 }
 cerr<<tested<<" "<<win<<" rank "<<lo<<".."<<hi<<" time "<<clock()/1e6<<endl;
}
