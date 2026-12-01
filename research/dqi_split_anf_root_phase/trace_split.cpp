// Exact classical reference, not reversible gate count or a submission.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <random>
#include <vector>
using V=std::vector<int>; using U=uint64_t;
int ex[8190],lg[4096]; U mulcnt=0,invcnt=0;
int rawmul(int a,int b){int r=0;for(;b;b>>=1){if(b&1)r^=a;a<<=1;if(a&4096)a^=4179;}return r;}
void init(){int g=2;for(g=2;g<4096;g++){int a=1,k=0;do{a=rawmul(a,g);k++;}while(a!=1&&k<4095);if(k==4095)break;}int a=1;for(int i=0;i<4095;i++){ex[i]=ex[i+4095]=a;lg[a]=i;a=rawmul(a,g);}assert(a==1);}
int mul(int a,int b){mulcnt++;return a&&b?ex[lg[a]+lg[b]]:0;}
int sq(int a){return a?ex[2*lg[a]]:0;}
int inv(int a){assert(a);invcnt++;return ex[4095-lg[a]];}
void trim(V& a){while(!a.empty()&&!a.back())a.pop_back();}
V monic(V a){trim(a);if(a.empty())return a;int d=inv(a.back());for(int &x:a)x=mul(x,d);return a;}
V rem(V a,const V& b){assert(!b.empty()&&b.back()==1);while(a.size()>=b.size()){int k=a.size()-b.size(),c=a.back();if(c)for(int i=0;i<(int)b.size()-1;i++)a[k+i]^=mul(c,b[i]);a.pop_back();trim(a);}return a;}
V quotient(V a,const V& b){assert(!b.empty()&&b.back()==1&&a.size()>=b.size());V q(a.size()-b.size()+1);while(a.size()>=b.size()){int k=a.size()-b.size(),c=a.back();q[k]=c;if(c)for(int i=0;i<(int)b.size()-1;i++)a[k+i]^=mul(c,b[i]);a.pop_back();trim(a);}assert(a.empty());return q;}
V gcd(V a,V b){b=monic(b);while(!b.empty()){V r=rem(a,b);a=b;b=monic(r);}return a;}
int eval(const V& a,int x){int z=0;for(auto i=a.rbegin();i!=a.rend();++i)z=mul(z,x)^*i;return z;}
V bm(const V&s){V C(71),B(71);C[0]=B[0]=1;int L=0,m=1,b=1;for(int n=0;n<70;n++){int d=0;for(int i=0;i<=L;i++)d^=mul(C[i],s[n-i]);if(!d){m++;continue;}V T=C;for(int i=0;i<71;i++)C[i]=mul(b,C[i])^(i>=m?mul(d,B[i-m]):0);if(2*L<=n){L=n+1-L;B=T;b=d;m=1;}else m++;}assert(C[0]);C.resize(L+1);std::reverse(C.begin(),C.end());return monic(C);}
int trace(int a){int z=0;for(int j=0;j<12;j++){z^=a;a=sq(a);}assert(z<2);return z;}
std::array<int,12> dual(){std::array<int,12>d{};for(int a=0;a<4096;a++){int v=0;for(int j=0;j<12;j++)v|=trace(rawmul(a,1<<j))<<j;for(int j=0;j<12;j++)if(v==(1<<j))d[j]=a;}for(int a:d)assert(a);return d;}
V recover(const V& L,const std::array<int,12>& d){if(L.size()==1)return {};if(L.size()==2)return {L[0]};std::array<V,12>P,T;P[0]=rem({0,1},L);for(int i=1;i<12;i++){V s(2*P[i-1].size()-1);for(int j=0;j<(int)P[i-1].size();j++)s[2*j]=sq(P[i-1][j]);P[i]=rem(s,L);}for(int j=0;j<12;j++){V t(L.size()-1);int a=d[j];for(int i=0;i<12;i++){for(int k=0;k<(int)P[i].size();k++)t[k]^=rawmul(a,P[i][k]);a=sq(a);}trim(t);T[j]=t;}std::vector<V> f{L};for(int j=0;j<12;j++){std::vector<V> next;for(auto &p:f){if(p.size()<=2){next.push_back(p);continue;}V u=gcd(p,rem(T[j],p));if(u.size()==1||u.size()==p.size()){next.push_back(p);continue;}next.push_back(u);next.push_back(quotient(p,u));}f=std::move(next);}V roots;for(auto&p:f){assert(p.size()==2&&p.back()==1);roots.push_back(p[0]);}std::sort(roots.begin(),roots.end());return roots;}
V values(const V&s,const V&L,const V&roots){int n=roots.size();V N(n),der(n);for(int j=0;j<n;j++){for(int k=0;k<=j;k++)N[n-1-j]^=mul(L[n-k],s[j-k]);if((j+1)&1)der[j]=L[j+1];}V a(n),b(n),prefix(n+1,1);for(int i=0;i<n;i++){a[i]=eval(N,roots[i]);b[i]=eval(der,roots[i]);assert(b[i]);prefix[i+1]=mul(prefix[i],b[i]);}if(n){int p=inv(prefix[n]);for(int i=n-1;i>=0;i--){a[i]=mul(a[i],mul(prefix[i],p));p=mul(p,b[i]);}}return a;}
V moments(const V&r,const V&e){V s(70);for(int j=0;j<(int)r.size();j++){int v=e[j];for(int k=0;k<70;k++){s[k]^=v;v=rawmul(v,r[j]);}}return s;}
U mix(U x){x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);}
int phase(const V&r,const V&e,U seed){int p=0;for(int j=0;j<(int)r.size();j++)p^=__builtin_parity(unsigned(e[j]&(mix(seed^r[j])&4095)));return p;}
int main(){init();auto d=dual();std::mt19937_64 rng(12709);U m[3]{},i[3]{},maxm[3]{};int cases=2048;for(int z=0;z<cases;z++){int w=z<36?z:(z<1024?35:rng()%36);V r,e;while((int)r.size()<w){int x=1+rng()%4095;if(std::find(r.begin(),r.end(),x)==r.end())r.push_back(x);}std::sort(r.begin(),r.end());for(int x:r)e.push_back(z%5?1+rng()%4095:1);V s=moments(r,e);mulcnt=invcnt=0;V L=bm(s);m[0]+=mulcnt;i[0]+=invcnt;maxm[0]=std::max(maxm[0],mulcnt);mulcnt=invcnt=0;V rr=recover(L,d);assert(rr==r);m[1]+=mulcnt;i[1]+=invcnt;maxm[1]=std::max(maxm[1],mulcnt);mulcnt=invcnt=0;V ee=values(s,L,rr);assert(ee==e&&moments(rr,ee)==s);assert(phase(r,e,z)==phase(rr,ee,z));m[2]+=mulcnt;i[2]+=invcnt;maxm[2]=std::max(maxm[2],mulcnt);}std::cout<<"{\"cases\":"<<cases<<",\"failures\":0,\"variable_muls_mean\":["<<double(m[0])/cases<<","<<double(m[1])/cases<<","<<double(m[2])/cases<<"],\"inversions_mean\":["<<double(i[0])/cases<<","<<double(i[1])/cases<<","<<double(i[2])/cases<<"],\"variable_muls_max\":["<<maxm[0]<<","<<maxm[1]<<","<<maxm[2]<<"]}\n";}
