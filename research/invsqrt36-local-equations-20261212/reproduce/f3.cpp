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
 int a,b,c,d;set<array<int,3>>h;
 while(cin>>a>>b>>c>>d){
  for(int x:{c,d,c^d})h.insert({a,b,x});
  for(int x:{a,b,a^b})h.insert({c,d,x});
 }
 cerr<<"p,d pairs "<<h.size()<<endl;
 long long n=0,t=0;
 for(auto z:h){
 int a=z[0],b=z[1],d=z[2];
 U P=W[a]&W[b];
 for(int alpha=0;alpha<2;alpha++){
 U R=P^(alpha?X[8]:0);
 mat C=G;C.pack(R);mat C2=C;C2.pack(F);bool ok=C2.solve(R);
 mat base=G;base.pack(F);
 for(int c=0;c<256;c++)if(c<(c^d)){
 U Q=(P^W[c])&W[d];
 for(int beta=0;beta<2;beta++){
 U S=Q^(beta?X[8]:0);
 mat B=C;B.pack(S);B.add(S&R);
 if(!B.solve(F))continue;
 n++;
 bool able=(base.solve(R)&&C2.solve(S));
 mat U1=base; U1.pack(S);
 mat U2=base; U2.pack(R^S);
 able=able||(base.solve(S)&&U1.solve(R))||(base.solve(R^S)&&U2.solve(R));
 if(able)t++;
 if(n<100000 || able)cout<<a<<" "<<b<<" "<<c<<" "<<d<<" "<<alpha+2*beta<<" "<<able<<"\n";
 }
 }
 }
 }
 cerr<<"valid "<<n<<" clean "<<t<<endl;
}
