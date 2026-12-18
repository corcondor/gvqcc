#include<bits/stdc++.h>
using namespace std;
using U=uint64_t;
template<int n>struct Bits{
 static constexpr int W=(n+63)/64;
 U v[W]{};
 void flip(int i){v[i/64]^=1ull<<(i&63);}
 void merge(const Bits&w,int j=0){for(;j<W;j++)v[j]^=w.v[j];}
};
int main(){
 constexpr int N=38679,H=1522;
 constexpr int W=(N+63)/64;
 using V=Bits<N>;using Q=Bits<H>;
 vector<pair<int,int>>A;
 for(int x,y;cin>>x>>y;)A.push_back({x,y});
 assert(A.size()==N);
 sort(A.begin(),A.end(),[](auto x,auto y){return make_pair(__builtin_popcount(x.first),x.first)<make_pair(__builtin_popcount(y.first),y.first);});
 vector<V>B(N),X(24);V Y,one;
 for(int i=0;i<N;i++){
  one.flip(i);auto[x,y]=A[i];if(y)Y.flip(i);
  for(int j=0;j<24;j++)if((x>>j)&1)X[j].flip(i);
 }
 function<void(V,int,int)>rec=[&](V v,int lo,int left){
  if(left){
   for(int k=lo;k<=24-left;k++){
    V z;U any=0;for(int i=0;i<W;i++){z.v[i]=v.v[i]&X[k].v[i];any|=z.v[i];}if(!any)continue;
    rec(z,k+1,left-1);
   }
   return;
  }
  for(int j=0;j<W;j++)while(v.v[j]){
   int p=j*64+__builtin_ctzll(v.v[j]);
   if(!B[p].v[j]){B[p]=v;return;}
   v.merge(B[p],j);
  }
 };
 for(int k=0;k<=6;k++){rec(one,0,k);}
 vector<Q> R(N);Q goal;int nr=0;
 auto project=[&](const V&u){
  Q z;
  for(int j=0;j<W;j++)for(U x=u.v[j];x;x&=x-1)z.merge(R[64*j+__builtin_ctzll(x)]);
  return z;
 };
 for(int i=N-1;i>=0;i--){
  if(!B[i].v[i/64])R[i].flip(nr++);
  else R[i]=project(B[i]);
 }
 assert(nr==H);goal=project(Y);

 // R is the projection to functions mod degree<=6 in coordinates of 1522 free rows.

 ofstream out("dall.dat",ios::binary);
 out.write((char*)&goal,sizeof(goal));out.close();
 cout<<"quotient "<<nr<<endl;
 map<int,int> stat;
 ofstream t("tall.dat",ios::binary);
 int nz=0;
 function<void(V,int,int,int)> top=[&](V v,int lo,int left,int idx){
  if(left){
   for(int k=lo;k<=24-left;k++){
    V z;U f=0;for(int i=0;i<W;i++){z.v[i]=v.v[i]&X[k].v[i];f|=z.v[i];}
    if(f)top(z,k+1,left-1,idx|(1<<k));
   }
   return;
  }
  Q a=project(v);bool any=false;for(auto g:a.v)any|=g!=0;
  if(any){nz++;t.write((char*)&idx,4);t.write((char*)&a,sizeof(a));stat[__builtin_popcount(idx>>14)]++;}
 };
 top(one,0,7,0);
 cout<<"nz "<<nz<<endl;
 for(auto[k,v]:stat)cout<<k<<" "<<v<<endl;
}
