// Exhaustive three paid products for a two-bit data map. Inputs and intermediates need not be erased.
#include <iostream>
#include <vector>
#include <algorithm>
#include <array>
using namespace std;
using u=unsigned;
struct space{
 u b[22]={};int n=0;
 u mod(u w) const{
   while(w){int i=31-__builtin_clz(w);if(!b[i])break;w^=b[i];}
   return w;
 }
 void add(u w){w=mod(w);if(w){b[31-__builtin_clz(w)]=w;n++;}}
 vector<u> all()const{
   vector<u>a{0};for(u w:b)if(w){int k=a.size();for(int j=0;j<k;j++)a.push_back(a[j]^w);}
   return a;
 }
};
u y0,y1;
vector<u> masks;
array<long long,4> visits;
bool go(space V,int t){
  visits[t]++;
  space L=V;L.add(y0);L.add(y1);
  if(L.n==V.n)return true;
  if(L.n-V.n>3-t)return false;
  auto S=V.all();
  bool strict=L.n-V.n==3-t;
  for(auto w:masks)for(auto x:S){
    u p=w&x;
    if(strict&&L.mod(p))continue;
    if(V.mod(p)==0)continue;
    space W=V;W.add(p);
    if(go(W,t+1))return true;
  }
  return false;
}
int main(){
  cin>>y0>>y1;
  int k;
  while(cin>>k){
    masks.clear();visits={};for(int i=0;i<k;i++){u z;cin>>z;masks.push_back(z|(z<<11));}
    space V;V.add(2047);V.add(2046<<11);
    cout<<go(V,0);
    for(auto z:visits) cout<<" "<<z;
    cout<<"\n";
  }
}
