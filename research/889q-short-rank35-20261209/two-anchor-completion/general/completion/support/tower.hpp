// SPDX-License-Identifier: Apache-2.0
#include "small_ranks.hpp"

int multiplyF(int a,int b,int d){int r=0,mod=d==3?0xb:d==6?0x43:0x1053;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a&(1<<d))a^=mod;}return r;}
int powerF(int a,int e,int d){int r=1;for(;e;e>>=1,a=multiplyF(a,a,d))if(e&1)r=multiplyF(r,a,d);return r;}
struct Tower{int degree,delta;Vec to,from;};
Tower tower(int d){
 int k=d/2,n=1<<d,h=1<<k,basepoly=k==3?0xb:0x43;
 int g=2;
 for(;g<n;g++){
  int y=0;for(int j=0;j<=k;j++)if(basepoly>>j&1)y^=powerF(g,j,d);
  if(!y)break;
 }
 assert(g<n);Vec embed(h);for(int i=0;i<h;i++)for(int j=0;j<k;j++)if(i>>j&1)embed[i]^=powerF(g,j,d);
 int y=0;for(;y<n;y++)if((y^powerF(y,h,d))==1)break;assert(y<n);
 int norm=powerF(y,h+1,d),delta=find(embed.begin(),embed.end(),norm)-embed.begin();assert(delta<h);
 Tower t{d,delta,Vec(n,-1),Vec(n)};
 for(int i=0;i<n;i++){int x=embed[i&(h-1)]^multiplyF(y,embed[i>>k],d);assert(t.to[x]==-1);t.to[x]=i;t.from[i]=x;}
 return t;
}
void linear_transform(const Vec& w,const Vec& f){
 int n=w.size();Vec rows(n);for(int a=0;a<n;a++)for(int b=0;b<n;b++)if((f[1<<b]>>a)&1)rows[a]|=1<<b;
 vector<pair<int,int>> ops;
 auto rowadd=[&](int a,int b){rows[b]^=rows[a];ops.push_back({a,b});};
 for(int bit=0;bit<n;bit++){int pivot=bit;while(pivot<n&&!(rows[pivot]&(1<<bit)))pivot++;assert(pivot<n);
  if(pivot!=bit){rowadd(pivot,bit);rowadd(bit,pivot);rowadd(pivot,bit);}
  for(int j=0;j<n;j++)if(j!=bit&&(rows[j]&(1<<bit)))rowadd(bit,j);
 }
 for(int i=0;i<n;i++)assert(rows[i]==1<<i);
 for(auto it=ops.rbegin();it!=ops.rend();++it)cx(w[it->first],w[it->second]);
}
template<size_t N> void smul(const Vec& a,const Vec& b,const Vec& z,const int(&terms)[N][3]){
 for(auto&p:terms){Vec l=select_bits(p[0],a),r=select_bits(p[1],b),out=select_bits(p[2],z);size_t l0=tape.size();
 for(size_t j=1;j<l.size();j++)cx(l[j],l[0]);for(size_t j=1;j<r.size();j++)cx(r[j],r[0]);
 size_t l1=tape.size();multiout({l[0],r[0]},out);undo(l0,l1);}
}
Vec subvec(const Vec& w,int start,int n){return Vec(w.begin()+start,w.begin()+start+n);}
