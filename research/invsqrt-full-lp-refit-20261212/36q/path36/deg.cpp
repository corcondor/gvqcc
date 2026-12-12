// GF(2) degree-span test: is target in span of monomials of degree<=d over base vectors?
#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u64;
int W; // words per vector
struct Basis{ vector<vector<u64>> v; vector<int> piv; 
  // reduce x; return true if independent (and add)
  bool add(vector<u64> x,bool keep=true){ for(size_t k=0;k<v.size();k++){int p=piv[k]; if(x[p>>6]>>(p&63)&1) for(int w=0;w<W;w++) x[w]^=v[k][w];}
    for(int w=0;w<W;w++) if(x[w]){ if(keep){int p=w*64+__builtin_ctzll(x[w]); v.push_back(x); piv.push_back(p);} return true;} return false;}
};
int main(int argc,char**argv){ FILE*f=fopen(argv[1],"rb"); int n,t; fread(&W,4,1,f); fread(&n,4,1,f); fread(&t,4,1,f);
  vector<vector<u64>> X(n,vector<u64>(W)),T(t,vector<u64>(W)); for(auto&x:X) fread(x.data(),8,W,f); for(auto&x:T) fread(x.data(),8,W,f);
  Basis B; auto andv=[&](const vector<u64>&a,const vector<u64>&b){vector<u64> r(W); for(int w=0;w<W;w++) r[w]=a[w]&b[w]; return r;};
  for(auto&x:X) B.add(x); int r1=B.v.size();
  auto test=[&](const char*name){ printf("%s rank=%zu",name,B.v.size()); for(int k=0;k<t;k++) printf(" t%d:%s",k,B.add(T[k],false)?"OUT":"in"); 
     // joint increment
     Basis C=B; int inc=0; for(int k=0;k<t;k++) inc+=C.add(T[k]); printf(" joint_inc=%d\n",inc); fflush(stdout);};
  test("D1");
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++) B.add(andv(X[i],X[j])); test("D2");
  int maxd=argc>2?atoi(argv[2]):3; if(maxd>=3){ for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){auto a=andv(X[i],X[j]); for(int k=j+1;k<n;k++) B.add(andv(a,X[k]));} test("D3");}
}
