// SPDX-License-Identifier: Apache-2.0
// Search exact phase-product tree schedules with recursive HMR phase debt.
// Objective is exact dyadic expected paid, then static HMR, then static paid.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <queue>
#include <tuple>
#include <vector>
using namespace std;
using U=uint64_t;using W=uint32_t;
constexpr U UNIT=1ULL<<24,INF=1ULL<<60;
struct Score{U cost=INF;W hm=0,paid=0;};
static bool lesss(Score a,Score b){return tie(a.cost,a.hm,a.paid)<tie(b.cost,b.hm,b.paid);}
static bool eq(Score a,Score b){return tie(a.cost,a.hm,a.paid)==tie(b.cost,b.hm,b.paid);}
static Score score_add(Score a,Score b){if(a.cost==INF||b.cost==INF)return {};return {a.cost+b.cost,a.hm+b.hm,a.paid+b.paid};}
struct Node{int a,b,n;};
struct Tree{vector<Node> nodes;vector<int> roots;};
struct Plan{Score s;Tree tree;vector<int> actions;};
static Plan P[25][7];
static int build(Tree&t,int lo,int n,int mode){
 if(n==1)return -lo-1;
 int a=n-1;
 if(mode==1)a=n/2;
 else if(mode==2)a=(n<=5?n-1:min(4,n/2));
 else if(mode==3)a=(n<=5?n-1:min(6,n/2));
 int x=build(t,lo,a,mode),y=build(t,lo+a,n-a,mode);
 t.nodes.push_back({x,y,n});return int(t.nodes.size())-1;
}
static Tree make(vector<int> parts,int mode){
 Tree t;int lo=0;for(int n:parts){assert(n>0);t.roots.push_back(build(t,lo,n,mode));lo+=n;}return t;
}
static Tree prefix_tree(int n){
 Tree t;int root=-1;for(int j=2;j<=n-1;j++){t.nodes.push_back({root,-j,j});root=t.nodes.size()-1;}
 t.roots={root,-n};return t;
}
static int avail(int x,W m){return x<0||(m>>x&1);}
static int cover(const Tree&t,int x,W m){
 if(x<0||(m>>x&1))return 1;
 return cover(t,t.nodes[x].a,m)+cover(t,t.nodes[x].b,m);
}
struct Q{Score s;W state;};
struct Cmp{bool operator()(const Q&a,const Q&b)const{return lesss(b.s,a.s);}};
static Plan solve(Tree t,int n,int width,bool prefix){
 int M=t.nodes.size();assert(M<=23);
 W F=1u<<M,L=F-1;vector<Score>d(size_t(F)*2);vector<W> prev(size_t(F)*2,~0u);vector<int8_t> act(size_t(F)*2);
 priority_queue<Q,vector<Q>,Cmp> pq;d[0]={0,0,0};pq.push({d[0],0});
 auto relax=[&](W v,W to,int action,Score edge){Score s=score_add(d[v],edge);if(lesss(s,d[to])){d[to]=s;prev[to]=v;act[to]=action;pq.push({s,to});}};
 while(!pq.empty()){
  Q q=pq.top();pq.pop();W state=q.state,m=state&L;int pop=__builtin_popcount(m);
  if(!eq(q.s,d[state]))continue;
  if(state==F)break;
  if(!(state&F)){
   bool can=true;int pay=t.roots.size()==3;
   if(prefix){
    // Last prefix produces a CZ; one-shorter prefix produces a CCZ.
    if(M&&((m>>(M-1))&1))pay=0;
    else if(M>=2&&((m>>(M-2))&1))pay=1;
    else can=false;
   }else for(int x:t.roots)can&=avail(x,m);
   if(can)relax(state,state|F,0,{U(pay)*UNIT,0,W(pay)});
  }
  for(int j=0;j<M;j++){
   W bit=1u<<j;
   if(!(m&bit)){
    if(pop<width&&avail(t.nodes[j].a,m)&&avail(t.nodes[j].b,m))
     relax(state,state|bit,j+1,{UNIT,0,1});
   }else{
    W rest=m^bit;int k=cover(t,j,rest),free=width-pop+1;
    assert(k>=2&&k<n&&free>=1&&free<=6);
    auto debt=P[k][free].s;
    if(debt.cost!=INF){
     // Every nested measurement coin is fair conditional on its parent.
     // n<=24 and each recursive subproblem strictly decreases in size.
     assert(!(debt.cost&1));
     relax(state,state^bit,-j-1,{debt.cost/2,debt.hm+1,debt.paid});
    }
   }
  }
 }
 Plan p;p.s=d[F];p.tree=move(t);
 if(p.s.cost==INF)return p;
 for(W v=F;v;v=prev[v]){assert(prev[v]!=~0u);p.actions.push_back(act[v]);}
 reverse(p.actions.begin(),p.actions.end());return p;
}
static void save(ostream&f,char kind,int n,int width,const Plan&p){
 f<<kind<<" "<<n<<" "<<width<<" "<<p.s.cost<<" "<<p.s.hm<<" "<<p.s.paid<<" "<<p.tree.nodes.size()<<" "<<p.tree.roots.size()<<" "<<p.actions.size()<<"\n";
 for(auto&x:p.tree.nodes)f<<x.a<<" "<<x.b<<" "<<x.n<<"\n";
 for(int x:p.tree.roots)f<<x<<" ";f<<"\n";for(int x:p.actions)f<<x<<" ";f<<"\n";
}
int main(int ac,char**av){
 assert(ac==2);ofstream f(av[1]);assert(f);
 for(int n=1;n<=24;n++)for(int s=0;s<=6;s++){
  if(n<=3){P[n][s].s={U(n==3)*UNIT,0,W(n==3)};continue;}
  if(s==0)continue;
  P[n][s]=solve(prefix_tree(n),n,s,true);
 }
 for(int n=4;n<=24;n++)for(int s=1;s<=6;s++)if(P[n][s].s.cost!=INF)save(f,'P',n,s,P[n][s]);
 for(int n:{23,24}){
  Plan best=P[n][6];bool prefix=true;
  cout<<"PREFIX "<<n<<" "<<double(best.s.cost)/UNIT<<" HMR "<<best.s.hm<<" static_paid "<<best.s.paid<<"\n";
  vector<vector<int>> parts;
  for(int a:{1,2,3,4,6,8,10,11,12})if(a<n)parts.push_back({a,n-a});
  for(auto ab:vector<pair<int,int>>{{1,1},{1,2},{1,3},{1,5},{1,8},{2,2},{2,4},{3,5},{4,4},{5,6},{7,8},{8,8}})
   if(ab.first+ab.second<n)parts.push_back({ab.first,ab.second,n-ab.first-ab.second});
  for(auto v:parts)for(int mode=0;mode<4;mode++){
   Plan p=solve(make(v,mode),n,6,false);
   if(lesss(p.s,best.s)){
    best=move(p);prefix=false;
    cout<<"IMPROVED "<<n<<" parts";for(int x:v)cout<<" "<<x;cout<<" mode "<<mode<<" expected_paid "<<double(best.s.cost)/UNIT<<" HMR "<<best.s.hm<<" static_paid "<<best.s.paid<<"\n"<<flush;
   }
  }
  cout<<"BEST "<<n<<" expected_paid "<<double(best.s.cost)/UNIT<<" HMR "<<best.s.hm<<" static_paid "<<best.s.paid<<" prefix "<<prefix<<"\n"<<flush;
  save(f,prefix?'B':'F',n,6,best);
 }
}
