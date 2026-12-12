// Enumerate all rank-two polar matrices of quadratic relations on the cut.
#include <vector>
#include <iostream>
#include <cstdint>
#include <cassert>
using namespace std;
using U=uint64_t;
int main(){
 int n,m;cin>>n>>m;assert(n<64 && m<32);
 vector<vector<U>> M(m,vector<U>(n));
 for(auto& row:M)for(auto& x:row)cin>>x;
 assert(cin);
 vector<U> x(n);
 for(unsigned f=1;f<(1U<<m);f++){
  auto& u=M[__builtin_ctz(f)];for(int i=0;i<n;i++)x[i]^=u[i];
  int a=1;while(a<n && !x[a])++a;
  assert(a<n);
  int b=__builtin_ctzll(x[a]);U A=x[a],B=x[b];bool ok=true;
  for(int i=1;i<n;++i)if(x[i]!=((((A>>i)&1)*B)^(((B>>i)&1)*A))){ok=false;break;}
  if(ok)cout<<A<<" "<<B<<" "<<(x[0]^(A&B))<<"\n";
 }
}
