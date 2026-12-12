#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u64; int W;
struct Basis{ vector<vector<u64>> v; vector<int> piv; bool add(vector<u64> x,bool keep=true){ for(size_t k=0;k<v.size();k++){int p=piv[k]; if(x[p>>6]>>(p&63)&1) for(int w=0;w<W;w++) x[w]^=v[k][w];}
 for(int w=0;w<W;w++) if(x[w]){ if(keep){v.push_back(x); piv.push_back(w*64+__builtin_ctzll(x[w]));} return true;} return false;}};
int main(int argc,char**argv){ FILE*f=fopen(argv[1],"rb"); int n,t; if(fread(&W,4,1,f)+fread(&n,4,1,f)+fread(&t,4,1,f)<3) return 1;
 vector<vector<u64>> X(n,vector<u64>(W)),T(t,vector<u64>(W)); for(auto&x:X) if(!fread(x.data(),8,W,f)) return 1; for(auto&x:T) if(!fread(x.data(),8,W,f)) return 1;
 Basis B; int d=atoi(argv[2]); vector<u64> one(W,~0ULL); B.add(one);
 function<void(int,int,vector<u64>)> rec=[&](int start,int left,vector<u64> cur){ for(int i=start;i<n;i++){ vector<u64> c(W); for(int w=0;w<W;w++) c[w]=cur[w]&X[i][w]; B.add(c); if(left>1) rec(i+1,left-1,c);} };
 rec(0,d,one); printf("D%d rank=%zu",d,B.v.size()); for(int k=0;k<t;k++) printf(" t%d:%s",k,B.add(T[k],false)?"OUT":"in"); printf("\n"); }
