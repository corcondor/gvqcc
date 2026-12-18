#include<bits/stdc++.h>
using namespace std;using U=uint64_t;using V=vector<U>;
int W,N,rank_;vector<V> B;long long it;
bool add(V x,int row=-1){
 for(int i=0;i<W;i++){
  while(x[i]){
   int k=i*64+__builtin_ctzll(x[i]);
   auto&z=B[k];
   if(z.empty()){
    if(row>=0){z.assign(x.begin()+i,x.end());rank_++;}
    return true;
   }
   it++;
   U * __restrict a=x.data()+i;const U* __restrict b=z.data();
   for(int j=0;j<W-i;j++)a[j]^=b[j];
  }
 }
 return false;
}
int main(int argc,char**argv){
 int n=atoi(argv[1]),d=atoi(argv[2]);vector<pair<int,int>>A;
 for(int x,y;cin>>x>>y;)A.push_back({x,y});
 sort(A.begin(),A.end(),[](auto x,auto y){return make_pair(__builtin_popcount(x.first),x.first)<make_pair(__builtin_popcount(y.first),y.first);});
 N=A.size();W=(N+63)/64;B.resize(64*W);
 vector<V> X(n,V(W));V Y(W),one(W);
 for(int i=0;i<N;i++){
  auto [x,y]=A[i];U m=1ull<<(i%64);one[i/64]|=m;if(y)Y[i/64]|=m;
  for(int j=0;j<n;j++)if(x>>j&1)X[j][i/64]|=m;
 }
 for(int deg=0;deg<=d;deg++){
  int total=0;
  function<void(int,int,V)> rec=[&](int k,int r,V v){
   if(!r){add(move(v),0);total++;return;}
   for(int j=k;j<=n-r;j++){
    V z(W);U p=0;
    for(int h=0;h<W;h++){z[h]=v[h]&X[j][h];p|=z[h];}
    if(p)rec(j+1,r-1,move(z));
   }
  };
  rec(0,deg,one);
  cout<<n<<" "<<N<<" "<<deg<<" nonzero "<<total<<" rank "<<rank_<<" out "<<add(Y)<<endl;
 }
}
