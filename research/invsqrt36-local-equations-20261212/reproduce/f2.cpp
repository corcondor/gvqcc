#include<bits/stdc++.h>
using namespace std;
using U=__uint128_t;
U F,M[128],W[256]; U X[9];
U read(){uint64_t x,y;cin>>x>>y;return U(x)<<64|y;}
int hi(U x){return x>>64?127-__builtin_clzll(x>>64):63-__builtin_clzll(x);}
struct mat{
 U B[128]={};
 void add(U x){while(x){int i=hi(x);if(!B[i]){B[i]=x;return;}x^=B[i];}}
 bool solve(U x){while(x){int i=hi(x);if(!B[i])return false;x^=B[i];}return true;}
 void pack(U p){for(int i=0;i<8;i++)add(p&X[i]);}
};
int main(){
 F=read();for(int i=0;i<68;i++){read();}
 for(int i=0;i<256;i++)W[i]=read();
 X[0]=U(0xcff0fcf0ff0f0fffULL)<<64|0xfff0ffffff0f0f00ULL;
 for(int i=0;i<8;i++)X[i+1]=W[1<<i];
 mat G;for(int i=0;i<8;i++)G.pack(X[i]);
 int a,b,c,d;while(cin>>a>>b>>c>>d){
 U p=W[a]&W[b],q=W[c]&W[d];
 for(int i=0;i<4;i++){
 U P=p^(i&1?X[8]:0),Q=q^(i&2?X[8]:0);
 mat R=G;R.pack(P);R.pack(Q);R.add(P&Q);
 if(R.solve(F))cout<<a<<" "<<b<<" "<<c<<" "<<d<<" "<<i<<"\n";
 }
 }
}
