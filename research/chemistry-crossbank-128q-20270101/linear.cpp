#include <algorithm>
#include <array>
#include <iostream>
#include <random>
#include <vector>
using namespace std;
using V=__uint128_t;
using Gates=vector<pair<int,int>>;
using Matrix=array<V,128>;
static int n;
V bit(int i){return V(1)<<i;}
int low(V a){return uint64_t(a)?__builtin_ctzll(uint64_t(a)):64+__builtin_ctzll(uint64_t(a>>64));}
Matrix tr(const Matrix &a){
 Matrix b{};
 for(int i=0;i<n;i++)for(V x=a[i];x;x&=x-1)b[low(x)]|=bit(i);
 return b;
}
Gates tri(Matrix &a,int w){
 Gates out;
 auto add=[&](int i,int j){a[j]^=a[i];out.emplace_back(i,j);};
 for(int i=0;i<n;i+=w){
  int first[128]={};int mask=(1<<w)-1;
  for(int j=i;j<n;j++){
   int b=(a[j]>>i)&mask;
   if(b){if(first[b])add(first[b]-1,j);else first[b]=j+1;}
  }
  for(int j=i;j<min(n,i+w);j++){
   V x=bit(j);
   for(int k=j+1;k<n;k++)if(a[k]&x){
    if(!(a[j]&x))add(k,j);
    add(j,k);
   }
  }
 }
 return out;
}
int main(){
 int m;mt19937 rng(271828);
 while(cin>>n>>m){
  Gates best(m);for(auto &p:best)cin>>p.first>>p.second;
  Matrix orig{},inv{};
  vector<int> p(n);
  for(int i=0;i<n;i++){p[i]=i;orig[i]=inv[i]=bit(i);}
  for(auto [i,j]:best)orig[j]^=orig[i];
  for(auto it=best.rbegin();it!=best.rend();++it)inv[it->second]^=inv[it->first];
  for(int t=0;t<460;t++){
   if(t>=20)for(int i=n-1;i>0;i--)swap(p[i],p[rng()%(i+1)]);
   bool back=t&1,rev=t&2;
   Matrix b{};const Matrix &src=back?inv:orig;
   for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(src[p[i]]&bit(p[j]))b[i]|=bit(j);
   if(rev)b=tr(b);
   auto left=tri(b,t<20?2+t/4:3+rng()%3);
   b=tr(b);auto right=tri(b,t<20?2+t/4:3+rng()%3);
   if(left.size()+right.size()>=best.size())continue;
   best.clear();
   for(auto [i,j]:right)best.emplace_back(p[j],p[i]);
   for(auto it=left.rbegin();it!=left.rend();++it)best.emplace_back(p[it->first],p[it->second]);
   if(rev)for(auto &g:best)swap(g.first,g.second);
   if(back!=rev)reverse(best.begin(),best.end());
  }
  cout<<best.size();for(auto [i,j]:best)cout<<" "<<i<<" "<<j;cout<<"\n";
 }
}
