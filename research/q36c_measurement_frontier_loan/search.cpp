// SPDX-License-Identifier: Apache-2.0
// Exact dyadic joint phase-debt pebbling. Search all prefix live sets <=6
// and ALL nonempty retirement subsets, not only one measurement per edge.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <queue>
#include <map>
#include <tuple>
#include <vector>
#include <unordered_map>
using namespace std;
using U=uint64_t;using W=uint32_t;
constexpr U UNIT=1ULL<<40,INF=1ULL<<60;
struct S{U paid=INF,hmr=INF;W sp=0,sh=0;};
bool lt(S a,S b){return tie(a.paid,a.hmr,a.sp,a.sh)<tie(b.paid,b.hmr,b.sp,b.sh);}
bool eq(S a,S b){return tie(a.paid,a.hmr,a.sp,a.sh)==tie(b.paid,b.hmr,b.sp,b.sh);}
S sum_score(S a,S b){if(a.paid==INF||b.paid==INF)return {};return {a.paid+b.paid,a.hmr+b.hmr,a.sp+b.sp,a.sh+b.sh};}
S scale(S a,int e){if(a.paid==INF)return {};U m=(1ULL<<e)-1;assert(!(a.paid&m)&&!(a.hmr&m));return {a.paid>>e,a.hmr>>e,a.sp,a.sh};}
S unit(W p,W h){return {U(p)*UNIT,U(h)*UNIT,p,h};}
struct Plan{S cost;vector<int> act;};
Plan P[25][8];
// Each segment lies between two surviving prefixes. A maximal active coin
// selects a single shared chain realizing all shorter prefix terms too.
map<pair<int,vector<int>>,S> memo;
S debt(const vector<int>&d,int free){
 if(d.empty())return unit(0,0);
 auto key=make_pair(free,d);auto it=memo.find(key);if(it!=memo.end())return it->second;
 vector<S> v(d.size()+1);v[0]=unit(0,0);
 for(size_t j=1;j<=d.size();j++){
  v[j]=sum_score(v[j-1],scale(P[d[j-1]][free].cost,1));
  if(d[j-1]>free+3)continue;
  for(size_t a=0;a<j;a++){
   S e=unit(0,0);
   for(size_t z=a;z<j;z++){
    int k=d[z];
    e=sum_score(e,scale(unit(max(0,k-2),max(0,k-3)),j-z));
   }
   auto c=sum_score(v[a],e);if(lt(c,v[j]))v[j]=c;
  }
 }
 memo.emplace(move(key),v.back());return v.back();
}
S erase(W r,W keep,int free){
 S cost=unit(0,__builtin_popcount(r));
 vector<int> d;int base=1;
 W m=r|keep;
 while(m){
  int j=__builtin_ctz(m),p=j+2;W bit=1u<<j;m^=bit;
  if(keep&bit){cost=sum_score(cost,debt(d,free));d.clear();base=p;}
  else d.push_back(p-base+1);
 }
 return sum_score(cost,debt(d,free));
}
struct Entry{S cost;W prev=~0u;int act=0;};
struct Q{S s;W st;};
struct Cmp{bool operator()(const Q&a,const Q&b)const{return lt(b.s,a.s);}};
Plan solve(int n,int s){
 int M=n-2;W flag=1u<<M,mask=flag-1;
 unordered_map<W,Entry> dist;dist.reserve(600000);
 priority_queue<Q,vector<Q>,Cmp> pq;dist.emplace(0,Entry{unit(0,0),~0u,0});pq.push({unit(0,0),0});
 auto relax=[&](W from,W to,int action,S x,S edge){
  S a=sum_score(x,edge);if(a.paid==INF)return;
  auto it=dist.find(to);
  if(it==dist.end()||lt(a,it->second.cost)){dist[to]={a,from,action};pq.push({a,to});}
 };
 U edges=0;
 while(!pq.empty()){
  auto [x,st]=pq.top();pq.pop();if(!eq(x,dist.at(st).cost))continue;
  if(st==flag)break;
  W live=st&mask;int k=__builtin_popcount(live);
  if(!(st&flag)){
   if(live&(1u<<(M-1)))relax(st,st|flag,0,x,unit(0,0));
   else if(live&(1u<<(M-2)))relax(st,st|flag,0,x,unit(1,0));
  }
  if(k<s){
   W can=((live<<1)|1)&mask&~live;
   while(can){W bit=can&-can;can^=bit;int j=__builtin_ctz(bit);relax(st,st|bit,j+2,x,unit(1,0));}
  }
  for(W r=live;r;r=(r-1)&live){
   W keep=live^r;int free=s-__builtin_popcount(keep);
   relax(st,st^r,-int(r),x,erase(r,keep,free));edges++;
  }
 }
 Plan p;auto it=dist.find(flag);if(it==dist.end())return p;
 p.cost=it->second.cost;
 for(W st=flag;st;){auto&e=dist.at(st);assert(e.prev!=~0u);p.act.push_back(e.act);st=e.prev;}
 reverse(p.act.begin(),p.act.end());
 if(n>=23)cout<<"BATCH_SEARCH "<<n<<" width "<<s<<" states "<<dist.size()<<" edges "<<edges<<" paid "<<double(p.cost.paid)/UNIT<<" expected_HMR "<<double(p.cost.hmr)/UNIT<<" static_paid "<<p.cost.sp<<" static_HMR "<<p.cost.sh<<"\n"<<flush;
 return p;
}
int main(int ac,char**av){
 assert(ac==2);ofstream f(av[1]);assert(f);
 for(int n=1;n<=24;n++)for(int s=0;s<=7;s++){
  if(n<=3){P[n][s].cost=unit(n==3,0);continue;}
  if(!s)continue;
  P[n][s]=solve(n,s);
  auto&p=P[n][s];if(p.cost.paid!=INF){
   f<<n<<" "<<s<<" "<<p.cost.paid<<" "<<p.cost.hmr<<" "<<p.cost.sp<<" "<<p.cost.sh<<" "<<p.act.size();
   for(int x:p.act)f<<" "<<x;f<<"\n";
  }
 }
 assert(f.good());
}
