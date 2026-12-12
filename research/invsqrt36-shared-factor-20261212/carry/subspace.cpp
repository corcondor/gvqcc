// Stochastic subspace recurrence for the seven-carry block.
// Original InvSqrt circuit builder Syed Asad Ali. See the enclosing NOTICE.
#include <bits/stdc++.h>
using namespace std;
using M=__uint128_t;
M bit(int j){return M(1)<<j;}
int low(M x){return uint64_t(x)? __builtin_ctzll(x):64+__builtin_ctzll(x>>64);}
int high(M x){return x>>64?127-__builtin_clzll(x>>64):63-__builtin_clzll(x);}
int pop(M x){return __builtin_popcountll(x)+__builtin_popcountll(x>>64);}
M ext(M x,int y){for(M u=x;u;u&=u-1)x|=bit(low(u)^y);return x;}
int norm(M x,int y){int a=y;for(;x;x&=x-1)a=min(a,low(x)^y);return a;}
struct State{int p;M L;M Q;int R;vector<array<int,4>>e;};
constexpr int n=7,s=3;
map<M,int> place; vector<M>spaces;vector<M>pay;vector<int>theta;
void init(M V,int k,int top,int piv){
 int idx=spaces.size();
 place[V]=idx;spaces.push_back(V);
 M A=ext(V,1);int t=1;for(int i=0;i<n-1;i++)if(V&bit(1<<i))A=ext(A,2<<i),t|=2<<i;
 pay.push_back(A);theta.push_back(t);
 if(k==s)return;
 for(int i=top;i<(1<<n);i++)if(!(i&piv)){
  int j=1<<(31-__builtin_clz(i));
  init(ext(V,i),k+1,2*j,piv|j);
 }
}
using Word=unsigned char;
struct Key{int p,l,r;bool operator<(const Key&o)const{return tie(p,l,r)<tie(o.p,o.l,o.r);}};
map<Key,int>codes;
vector<State>states;
int code(int p,M V,int R){
 int L=place.at(V);int r=norm(pay[L],R);
 Key key{p,L,r};if(codes.count(key))return codes.at(key);
 int z=states.size();codes[key]=z;states.push_back({p,V,pay[L],r,{}});return z;
}
int main(int argc,char**argv){
 int relaxation=argc>1?atoi(argv[1]):1;assert(relaxation>=1&&relaxation<=3);init(1,0,1,0);int m=spaces.size();cerr<<m<<" spaces\n";
 vector<vector<pair<M,int>>>cut(m);
 for(int i=0;i<m;i++){
  M L=spaces[i]; set<M>D;
  for(int j=1;j<(1<<n);j++){
    M V=1;for(M t=L;t;t&=t-1){int k=low(t);if(!__builtin_parity(j&k))V|=bit(k);}
    if(V!=L&&D.insert(V).second)cut[i].emplace_back(V,low(L^V));
  }
 }
 int root=code(0,1,0),terminal=code(n+1,1,0);long long tot=0;
 for(int z=0;z<int(states.size());z++){
    auto [p,L,Q,R,es]=states[z];int I=place.at(L);
    for(auto [H,u]:cut[I])es.push_back({code(p,H,R),code(p,H,R^u),-1,u});

    int accessible=(1<<min(p+1,n))-1;
    for(M q=Q;q;q&=q-1){
      int v=low(q);
      if(!v||v>accessible||(L&bit(v)))continue;
      if(pop(L)<(1<<s))es.push_back({code(max(p,1+(31-__builtin_clz(v))),ext(L,v),R),-1,v,0});
    }
    for(auto [H,u]:cut[I]){
       M A=pay[place.at(H)];
       for(M q=A;q;q&=q-1){
         int v=low(q);
         if(!v||v>accessible)continue;
         M V=ext(H,u^v);if(L==V)continue;
         es.push_back({code(max(p,1+31-__builtin_clz(v)),V,R),-1,v,u});
       }
    }
    // Direct injection of the next digit, even without an empty slot.
    if(p<n && (theta[I]&(1<<p)))es.push_back({code(p+1,L,R),-1,n+1,0});
    // A free selector step gives g_i from g_{i-1}. A direct CCZ
    // can repay one additional step from a live g_{i-2}.
    bool coordinate=true;
    for(M vv=L;vv;vv&=vv-1){int u=low(vv);if(u&&!(L&bit(u&-u)))coordinate=false;}
    if(relaxation==1 || (relaxation==3&&coordinate)){
      for(int i=1;i<n&&i<p;i++)if(theta[I]&(1<<(i-1)))
        es.push_back({code(p,L,R^(1<<i)),-1,0,1<<i});
    }else{
      M B=Q;
      for(int i=1;i<n && i<p;i++)if(theta[I]&(1<<(i-1)))B=ext(B,1<<i);
      for(M q=B;q;q&=q-1){
       int u=low(q);
       if(!u||u>=(1<<p)||norm(Q,u)!=u)continue;

       es.push_back({code(p,L,R^u),-1,0,u});
      }
    }
    if(p==n&&(L&bit(1<<(n-1))))es.push_back({code(n+1,L,R),-1,n,0});
 
    sort(es.begin(),es.end());es.erase(unique(es.begin(),es.end(),[](auto a,auto b){return a[0]==b[0]&&a[1]==b[1];}),es.end());
    tot+=es.size();states[z].e=es;
 }
 cerr<<states.size()<<" states, "<<tot<<" edges\n";
 vector<int>order(states.size());iota(order.begin(),order.end(),0);sort(order.begin(),order.end(),[](int a,int b){return pop(states[a].L)<pop(states[b].L);});
 // Each paid step increases live dimension by at most one. A finite
 // path of at most h paid actions has at most h+3 random coins.
 constexpr long long unit=1LL<<31,inf=1LL<<58;
 vector<long long>V(states.size(),inf);
 for(int h=0;h<=28;h++){
   auto U=V;
   for(int z:order){
    if(z==terminal){U[z]=0;continue;}
    U[z]=inf;
    for(auto [a,b,i,k]:states[z].e){
      long long g=inf;
      if(i<0){
        if(U[a]<inf&&U[b]<inf){
          assert((U[a]+U[b])%2==0);
          g=(U[a]+U[b])/2;
        }
      }else if(V[a]<inf)g=unit+V[a];
      U[z]=min(U[z],g);
    }
   }
   if(V==U){
     cerr<<"stable horizon "<<h<<", paid = "<<V[0]/double(unit)<<"\n";
     assert(V[0]==(relaxation==2?81LL:82LL)*(unit/8));
     
     return 0;
   }
   V.swap(U);
 }
 return 1;
}
