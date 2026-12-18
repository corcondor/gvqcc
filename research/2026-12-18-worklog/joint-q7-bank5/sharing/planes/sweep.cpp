#include<bits/stdc++.h>
using namespace std;
struct Eq{
 int g;vector<pair<int,int>> t;
};
template<int R>struct Check{
 vector<Eq> rows;int n=1;
 int state=0;
 int val[1024]={},hist[1024]={};
 using V=array<uint64_t,R>;
 vector<V>B;vector<int>seen;
 Check(string fname){
  ifstream in(fname);
  int q,k,t;
  int Z[16384]={};
  while(in>>q>>k){
   auto&e=rows.emplace_back();e.g=q;
   while(k--){in>>t;int m=t&16383,p=t>>14;
    if(!Z[m]){Z[m]=n++;if(__builtin_popcount(p)==1)n++;}
    e.t.push_back({Z[m],p});hist[p]++;
   }
  }
  assert(n<64*R);B.resize(n);seen.resize(n);
  
 }
 // Two independent unknowns per six-base mask, one per five-base mask.
 // The right side is bit 0. A pivot there means inconsistency.
 int test(int a,int b){
  ++state;
  for(int p=1;p<1024;p++)if(hist[p]){
   int i=__builtin_ctz(p),j=31-__builtin_clz(p);
   val[p]=(i==j)?((a>>i&1)|((b>>i&1)<<1)):(((a>>i)&(b>>j))^((a>>j)&(b>>i)))&1;
  }
  int k=0;for(auto &e:rows){
   V v{};v[0]=e.g;
   for(auto [j,p]:e.t){
     int w=val[p];v[j>>6]^=uint64_t(w)<<(j&63);
     if((j&63)==63&&w>1)v[(j>>6)+1]^=1;
   }
   for(int w=R-1;w>=0;w--)while(v[w]){
    int t=64*w+63-__builtin_clzll(v[w]);
    if(t==0)return k;
    if(seen[t]!=state){seen[t]=state;B[t]=v;goto next;}
    for(int l=0;l<=w;l++)v[l]^=B[t][l];
   }
   next:k++;
  }
  return -1;
 }
};
inline int wedge(int a,int b,int i,int j){return (((a>>i)&(b>>j))^((b>>i)&(a>>j)))&1;}
int main(int argc,char**argv){
 Check<20>x("psmall.txt");Check<64>y("pfull.txt");
 int tot=0,stage=0,partial=0,full=0;
 
 ofstream out("survive.txt");
 for(int i=0;i<10;i++)for(int j=i+1;j<10;j++)for(int a=1<<i;a<2<<i;a++)for(int b=1<<j;b<2<<j;b++)if(!(b>>i&1)){
  tot++;
  bool shortcut=!(wedge(a,b,3,4)^wedge(a,b,3,5))&&!wedge(a,b,3,8)&&!wedge(a,b,3,9);
  if(shortcut){assert(x.test(a,b)>=0);continue;}
  stage++;
  if(x.test(a,b)>=0)continue;
  partial++;
  int k=y.test(a,b);if(k>=0)continue;
  full++;out<<a<<" "<<b<<"\n";
 }
 cout<<"total, parity, free linear, restricted linear "<<tot<<" "<<stage<<" "<<partial<<" "<<full<<endl;

}
