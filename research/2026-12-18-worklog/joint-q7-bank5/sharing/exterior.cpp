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
 constexpr int N=9407,H=677;
 constexpr int W=(N+63)/64;
 using V=Bits<N>;using Q=Bits<H>;
 vector<pair<int,int>>A;
 for(int x,y;cin>>x>>y;)A.push_back({x,y});
 assert(A.size()==N);
 sort(A.begin(),A.end(),[](auto x,auto y){return make_pair(__builtin_popcount(x.first),x.first)<make_pair(__builtin_popcount(y.first),y.first);});
 vector<V>B(N),X(16);V Y,one;
 for(int i=0;i<N;i++){
  one.flip(i);auto[x,y]=A[i];if(y)Y.flip(i);
  for(int j=0;j<16;j++)if((x>>j)&1)X[j].flip(i);
 }
 function<void(V,int,int)>rec=[&](V v,int lo,int left){
  if(left){
   for(int k=lo;k<=16-left;k++){
    V z;for(int i=0;i<W;i++)z.v[i]=v.v[i]&X[k].v[i];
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
 for(int k=0;k<=6;k++)rec(one,0,k);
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

 // R is the projection to functions mod degree<=6 in coordinates of 677 free rows.
 vector<Q> T(65536);
 for(int i=0;i<N;i++) T[A[i].first]=R[i];
 for(int j=1;j<65536;j*=2) for(int i=0;i<65536;i++) if(!(i&j))T[i].merge(T[i|j]);
 int nz=0;
 for(int i=0;i<65536;i++){
  bool nonzero=false;
  for(auto x:T[i].v)nonzero|=x!=0;
  if(__builtin_popcount(i)<7) assert(!nonzero);
  if(__builtin_popcount(i)==7)nz+=nonzero;
 }
 cout<<"dimension "<<nr<<" nonzero degree 7 columns "<<nz<<endl;
 vector<Q> C(H);int rank=0;
 auto add=[&](Q z,bool inc){
  for(int j=0;j<Q::W;j++)while(z.v[j]){
   int i=64*j+__builtin_ctzll(z.v[j]);
   if(!C[i].v[j]){if(inc){C[i]=z;rank++;}return false;}
   z.merge(C[i],j);
  }
  return true;
 };
 vector<int> I(N);iota(I.begin(),I.end(),0);reverse(I.begin(),I.end());

 // If a nonzero linear form a occurs as a factor of the top wedge, then
 // the target agrees with degree <=6 separately on both hyperplanes a=0,1.
 set<int>S;
 for(int t=1;t<4096;t++){
  bool ok=true;
  for(int h=0;h<2;h++){
   C.assign(H,{});rank=0;
   for(int i:I) if(__builtin_parity(A[i].first&t)==h){
    add(R[i],true);if(rank==H)break;
   }
   if(!add(goal,false)){ok=false;break;}
  }
  if(ok)S.insert(t);
 }
 cout<<"single directions first 12, remaining "<<S.size()<<" of 4095"<<endl;
 // The top wedge has dimension 7 in 16 dimensions. Its intersections with
 // prefix spaces of dimensions 11,12,13 have dimension >=2,3,4.
 // For a candidate prefix L, expand its wedge coordinates, project out its
 // pivot columns from the remaining factors, and relax the rest to any form.
 vector<Q> D(65536);
 vector<vector<int>> frontier;
 for(int a:S)if(a<1024)frontier.push_back({a});
 for(int k=2;k<=4;k++){
  vector<vector<int>> next;
  long long checked=0;
  vector<int> M;
  for(int i=0;i<65536;i++)if(__builtin_popcount(i)==7-k)M.push_back(i);
  for(auto &L:frontier){
  int piv=0;
  vector<int>G={0};for(int a:L){
   int root=1<<(31-__builtin_clz(a));assert(!(root&piv));piv|=root;
   set<int>Z;
   for(int m:G)for(int r=a&~m;r;r&=r-1){
    int t=m|(r&-r);if(!Z.count(t))Z.insert(t);else Z.erase(t);
   }
   G.assign(Z.begin(),Z.end());
  }
  for(int m=0;m<65536;m++)if(!(m&piv)&&__builtin_popcount(m)==8-k){
   Q z;
   for(int t:G)if(!(m&t))z.merge(T[m|t]);
   D[m]=z;
  }
  for(int c=1<<(32-__builtin_clz(L.back()));c<1<<(9+k);c++)if(!(c&piv)){
   if(k<4){
    bool accepted=S.count(c);
    for(int m=1;m<(1<<(k-1))&&accepted;m++){
      int z=c;
      for(int i=0;i<k-1;i++)if(m>>i&1)z^=L[i];
      if(!S.count(z))accepted=false;
    }
    if(!accepted)continue;
   }
   int pivot=piv|(1<<(31-__builtin_clz(c)));
   C.assign(H,{});rank=0;
   for(int m:M)if(!(m&pivot)){
    Q z;
    for(int r=c&~m;r;r&=r-1)z.merge(D[m|(r&-r)]);
    add(z,true);
   }

   checked++;
   if(add(goal,false)){next.push_back(L);next.back().push_back(c);}
  }
  }
  cout<<"dimension "<<k<<" tested "<<checked<<" accepted "<<next.size()<<endl;
  frontier.swap(next);
 }
 assert(frontier.empty());
}
