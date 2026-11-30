// Fixed-profile polynomial shear using V13's genus-one rank42 tensor.
// A[0..n-1], B[0..n-1] at words 0..34, 35..69. A0 unused.
// B <- (1 + sum_{j>=1} A_j X^j)*B mod X^n; arbitrary B.
// No HMR. Does not implement coherent variable valuation or whole Padé.
#include "core.hpp"
#include "elliptic_tensor.inc"
constexpr int N0=420,S=887;
void field(Full&t,int a,int b,int d){products(t,a,b,d,baseT,S);}
void plain(Full&t,int lo,int hi){for(int i=hi-1;i>=lo;i--)for(int j=lo;j<i;j++)field(t,12*(i-j),N0+12*j,N0+12*i);}
void cross(Full&t,int lo,int mid,int hi){vector<int>A,B,O;for(int i=mid-1;i>=lo;i--)A.push_back(N0+12*i);for(int j=1;j<hi-lo;j++)B.push_back(12*j);for(int j=mid;j<hi;j++)O.push_back(N0+12*j);bulkcross(t,A,B,O,S);}
void balanced(Full&t,int lo,int hi){if(hi-lo<2)return;int m=(lo+hi)/2;balanced(t,m,hi);cross(t,lo,m,hi);balanced(t,lo,m);}
void blocked(Full&t,int n){for(int lo=(n-1)/3*3;lo>=0;lo-=3){int mid=min(n,lo+3);if(mid<n){if((mid-lo)*(n-mid)<=n-lo-1){for(int i=mid;i<n;i++)for(int j=lo;j<mid;j++)field(t,12*(i-j),N0+12*j,N0+12*i);}else cross(t,lo,mid,n);}plain(t,lo,mid);}}
void testfixture(string p,int n,bool invmode){U batches=1,nq=840,nb=M+37,N=512;L seed=20261130;ofstream f(p,ios::binary);f.write((char*)&batches,4);f.write((char*)&nq,4);f.write((char*)&nb,4);vector<V>x(nq),out(nq),b(nb);V phi{};mt19937_64 rng(seed+n);for(int k=0;k<N;k++){P A(35),B(35),C;for(auto&v:A)v=rng()%4096;for(auto&v:B)v=rng()%4096;C=B;for(int i=0;i<n;i++)for(int j=0;j<i;j++)C[i]^=mul(A[i-j],B[j]);for(int i=0;i<35;i++){setword(x,12*i,A[i],k);setword(out,12*i,A[i],k);setword(x,N0+12*i,invmode?C[i]:B[i],k);setword(out,N0+12*i,invmode?B[i]:C[i],k);}}f.write((char*)&N,4);f.write((char*)&seed,8);f.write((char*)x.data(),64*nq);f.write((char*)b.data(),64*nb);f.write((char*)out.data(),64*nq);f.write((char*)&phi,64);}
int main(int argc,char**argv){assert(argc==5);init();for(auto [l,v]:ellipticTensor)baseT.push_back({l,l,v});for(int i=0;i<12;i++)for(int j=0;j<12;j++){int v=0;for(auto e:baseT)if((e.l>>i&1)&&(e.r>>j&1))v^=e.v;assert(v==mul(1<<i,1<<j));}string mode=argv[1];int n=atoi(argv[2]);assert(n>=2&&n<=35);bool invmode=atoi(argv[4]);if(mode=="cases"){testfixture(argv[3],n,invmode);return 0;}Full t;if(mode=="balanced")balanced(t,0,n);else if(mode=="blocked")blocked(t,n);else if(mode=="plain")plain(t,0,n);else return 2;assert(t.a[8].empty()&&t.a[9].empty());for(int j=2;j<=7;j++)for(auto&v:t.a[j]){if(v>=840){assert(v==887||v==888);v-=47;}}if(invmode){reverse(t.ops.begin(),t.ops.end());for(int j=2;j<=7;j++)reverse(t.a[j].begin(),t.a[j].end());}t.width=842;t.writefull(argv[3]);}
