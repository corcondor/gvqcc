#include<bits/stdc++.h>
using namespace std;using U=uint32_t;using W=uint64_t;
using V=unsigned long long __attribute__((vector_size(64)));
struct C{U s,m;W a;};
int n,t,r,qc;U S[180];C P[300];
V vec[300],q[300],d[160],T[4][64],E[25],prefix[25];
int main(int argc,char**argv){
 cin>>n>>t>>r>>qc;
 for(int i=0;i<n+22+r;i++)cin>>S[i];
 vector<vector<int>> sw(38);
 W A[30]; for(int i=0;i<qc;i++)cin>>A[i];
 V Z[260]{};for(int i=0;i<44+2*r;i++){
  cin>>P[i].s>>P[i].m>>P[i].a;
 }
 static V D[9];for(int j=0;j<9;j++)for(int it=0;it<512;it++)D[j][it>>6]|=W((it>>j)&1)<<(it&63);
 for(int i=0;i<44+2*r;i++)for(int j=9;j<n;j++)if(P[i].s>>j&1)sw[j].push_back(i);
 vector<int> sx[25];for(int i=0;i<qc;i++)for(int j=0;j<22+r;j++)if(S[j+n]>>i&1)sx[i].push_back(j);
 for(int arg=1;arg<argc;arg++){
 int y=atoi(argv[arg]);
 for(int i=0;i<qc;i++){E[i]=V{}^-W((A[i]>>y)&1);for(int j=0;j<9;j++)if(S[j]>>i&1)E[i]^=D[j];}
 for(int i=0;i<44+2*r;i++){vec[i]=V{}^-W((P[i].a>>y)&1);for(int j=0;j<9;j++)if(P[i].s>>j&1)vec[i]^=D[j];}
 for(int z=0;z<(1<<(n-9));z++){
  if(z){
   int j=9+__builtin_ctz(z);for(int i:sw[j])vec[i]=~vec[i];for(U w=S[j];w;w&=w-1)E[__builtin_ctz(w)]=~E[__builtin_ctz(w)];
  }
  auto calc=[&](int i){U m=P[i].m;V v=vec[i];while(m){v^=d[__builtin_ctz(m)];m&=m-1;}return v;};
  for(int i=0;i<22;i++)d[i]=(calc(2*i)&calc(2*i+1))^-W(((P[2*i].a&P[2*i+1].a)>>y)&1);
  for(int i=0;i<4;i++)for(int j=1;j<64;j++)T[i][j]=T[i][j&(j-1)]^d[6*i+__builtin_ctz(j)];
  auto f=[&](int i){U m=P[i].m;return vec[i]^T[0][m&63]^T[1][m>>6&63]^T[2][m>>12&63]^T[3][m>>18];};
  for(int i=22;i<22+r;i++)d[i]=(f(2*i)&f(2*i+1))^-W(((P[2*i].a&P[2*i+1].a)>>y)&1);
  V pass=~V{};
  for(int i=0;i<qc;i++){V delta=E[i];for(int j:sx[i])delta^=d[j];pass&=~delta;
   if(!(pass[0]|pass[1]|pass[2]|pass[3]|pass[4]|pass[5]|pass[6]|pass[7]))break;}
  for(int j=0;j<8;j++)for(W u=pass[j];u;u&=u-1)cout<<y<<" "<<(((z^(z>>1))<<9)|(j<<6)|__builtin_ctzll(u))<<endl;
 }}
 cerr<<clock()/1.e6<<endl;
}
