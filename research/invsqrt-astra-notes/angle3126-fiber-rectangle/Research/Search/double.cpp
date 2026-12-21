#include<bits/stdc++.h>
using namespace std;using U=uint64_t;
int bit(U a){return __builtin_ctzll(a);}
struct Basis{
 U B[64]{},R[64]{};
 U rem(U x){while(x&&B[bit(x)])x^=B[bit(x)];return x;}
 U reduce(U x){for(int i=0;i<64;i++)if((x>>i)&1)x^=B[i];return x;}
 U add(U x,U y=0){
  while(x){int i=bit(x);if(!B[i]){B[i]=x;R[i]=y;return 0;}x^=B[i];y^=R[i];}
  return y;
 }
};
int main(){
 U F[55][55],H[55][55],l[55];int n;
 mt19937_64 ran(2177);
 while(cin>>n){
  Basis prev;int k=0;
  for(int i=0;i<n;i++){
   cin>>l[i];if(!l[i])k++;prev.add(l[i]);
   for(int j=0;j<n;j++)cin>>F[i][j]>>H[i][j];
  }
  Basis pairs;
  for(int i=0;i<k;i++)for(int j=0;j<k;j++)pairs.add(F[i][j]);
  bool done=false;
  for(int attempt=0;!done&&attempt<12;attempt++){
   U t=(1ull<<(n-1))^((ran()&((1ull<<(n-1))-1))&~((1ull<<k)-1));
   Basis presolve;
   vector<U> vec;
   for(int i=0;i<k;i++){
    U x=0;for(U a=t;a;a&=a-1)x^=F[i][bit(a)];
    U u=presolve.add(pairs.reduce(x),1ull<<i);
    if(u)vec.push_back(u);
   }
   shuffle(vec.begin(),vec.end(),ran);
   U A[55]={},B[55]={},v=0;
   for(U it=1;it<min(1ull<<vec.size(),240000ull);it++){
    U delta=vec[bit(it)];v^=delta;
    for(U z=delta;z;z&=z-1){int i=bit(z);for(int j=0;j<n;j++)A[j]^=F[i][j],B[j]^=H[i][j];}
    Basis solve;
    for(int j=0;j<k;j++)solve.add(A[j],1ull<<j);
    U rhs=0;for(U a=t;a;a&=a-1)rhs^=A[bit(a)];
    U u=solve.add(rhs,t);if(!u)continue;
    U image=0;for(U a=u;a;a&=a-1)image^=B[bit(a)];
    if(!prev.rem(image))continue;
    done=true;cout<<u<<" "<<v<<" "<<it<<endl;break;
   }
  }
  if(!done)cout<<"0 0 0"<<endl;
 }
}
