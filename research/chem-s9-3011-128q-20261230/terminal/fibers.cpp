#include <bits/stdc++.h>
using namespace std;
using u=uint32_t;
const int N=1219,L=123,M=N-8*L,S=(M+63)/64;
struct bits{ uint64_t d[S]; bits operator^(const bits&v)const{bits r;for(int i=0;i<S;i++)r.d[i]=d[i]^v.d[i];return r;}};
struct row{u b[30]={};int rank=0; void add(u x){while(x){int j=31-__builtin_clz(x); if(b[j])x^=b[j];else{b[j]=x;rank++;return;}}} };
u A[L][8],B[L][8],D[M]; bits extra[2],loc[L];row plane[L];long long cnt=0,fail=0,extra_masks=0;
template<class T>void read(T &x){if(fread(&x,sizeof x,1,stdin)!=1)abort();}
int main(){
 read(A);read(B);read(D);read(extra);read(loc);
 for(int i=0;i<L;i++)for(auto a:A[i])plane[i].add(a);
 auto test=[](int i,int j,int l,const row&r,const bits&T){
  for(int a=0;a<4;a++){
   auto t=T;if(a&1)t=t^extra[0];if(a&2)t=t^extra[1];if(i<0&&a==0)continue;
   row b=r;
   for(int q=0;q<S&&b.rank<30;q++){
    auto m=t.d[q];
    while(m&&b.rank<30){b.add(D[q*64+__builtin_ctzll(m)]);m&=m-1;}
   }
   cnt++;
   if(b.rank<30){
    if(fail<10)printf("failed%d %d %d %d => %d\n",i,j,l,a,b.rank);
    fail++;
   }
  }
 };
 test(-1,-1,-1,{},{}); long long nh=0,weight[124]={};
 for(int i=0;i<L;i++){
  row r=plane[i];test(i,-1,-1,r,loc[i]);
  for(int j=0;j<i;j++){
   row z=r;for(auto u:A[j])z.add(u);
   test(i,j,-1,z,loc[i]^loc[j]);
   for(int l=0;l<j;l++){
    row t=z;for(auto v:A[l])t.add(v);
    test(i,j,l,t,loc[i]^loc[j]^loc[l]);
   }
   for(int v=1;v<8;v++)z.add(B[i][v]^B[i][0]^B[j][v]^B[j][0]);
   vector<u>sol{0};for(int l=0;l<30;l++){
    if(!z.b[l]){int q=sol.size();for(int a=0;a<q;a++)sol.push_back(sol[a]^(1u<<l));}
    else for(auto &w:sol)w^=__builtin_parity(w&z.b[l])<<l;
   }
   for(auto v:sol)if(v){
    int n=2; int active[L]={i,j};
    for(int q=0;q<L;q++)if(q!=i&&q!=j){
     bool good=true;for(auto x:A[q])if(__builtin_parity(x&v)){good=false;break;}
     if(good)for(int k=1;k<8;k++)if(__builtin_parity((B[i][k]^B[i][0]^B[q][k]^B[q][0])&v)){good=false;break;}
     if(good)active[n++]=q;
    }
    weight[n]++;nh++;
    if(n>=4){
     if(n>12)abort();
     for(int mask=0;mask<(1<<n);mask++)if(__builtin_popcount(mask)>=4){
      bits val={};
      row checkrow;
      for(int h=0;h<n;h++)if(mask>>h&1){
       val=val^loc[active[h]];
       for(auto u:A[active[h]])checkrow.add(u);
      }
      test(i,j,-2,checkrow,val);extra_masks++;
     }
    }
   }
  }
 }
 if(fail) return 1;
 printf("%lld %lld %lld",cnt,nh,extra_masks);
 for(int i=2;i<=12;i++)printf(" %lld",weight[i]);
 puts("");
}
