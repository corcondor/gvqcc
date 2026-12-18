// Random label prefix followed by bounded DFS of row/label incidence intersections.
#include<bits/stdc++.h>
using namespace std; using U=uint32_t;using W=uint64_t;using X=__uint128_t;
int r,n,N,low[2];vector<int> y,reg[2];vector<U>vset[2];U pi_[77],hh[77],gg[77],aa[25];
vector<U> opt[77];
struct Basis{U a[30]={};X b[30]={};int n=0;
 bool add(U x,X v=0){while(x){int j=__builtin_ctz(x);if(!a[j]){a[j]=x;b[j]=v;n++;return true;}x^=a[j];v^=b[j];}return false;}
 pair<U,X> red(U x){X v=0;while(x){int j=__builtin_ctz(x);if(!a[j])break;x^=a[j];v^=b[j];}return {x,v};}
};
struct Col{U v;X h;};vector<Col>cols[2];
constexpr int K=128;
struct Masks{W data[2][K]={};};
vector<pair<int,U>>labels;
int floor0,floor1; int len[2],nr[2];long long attempts=0,nodes=0;int best=0;
vector<int>selected;vector<Masks>maskv;vector<int>anchors;
bool first=true;
bool dfs(const Masks&M,int st,int want){
 nodes++;
 if(!want){
  attempts++;int rk=0;vector<U>sol;
  for(int t=0;t<2;t++){
   Basis B;for(int i=0;i<len[t];i++)for(W x=M.data[t][i];x;x&=x-1){
    U v=cols[t][64*i+__builtin_ctzll(x)].v;if(B.add(v))sol.push_back(v);}
   rk+=B.n;
  }
  if(rk>=floor0+floor1){int x0=0;for(auto e:sol)if(e&((1<<nr[0])-1))x0++;if(x0<floor0||rk-x0<floor1)return false;best=rk; if(first)return true;
   cout<<"{\"rank\":"<<rk<<",\"labels\":{";bool comma=false;for(int j:anchors){if(comma)cout<<",";cout<<"\""<<j<<"\":"<<opt[j][0];comma=true;}
   for(int j:selected){auto [w,x]=labels[j];cout<<",\""<<w<<"\":"<<x;}cout<<"},\"basis\":[";for(int j=0;j<(int)sol.size();j++){if(j)cout<<",";cout<<sol[j];}cout<<"]}"<<endl;
  }
  static int done=0; if(best){best=0;return ++done>=256;}return false;
 }
 Masks m;
 for(int a=st;a+want<=int(labels.size());a++){
  if(selected.size()&&labels[selected.back()].first==labels[a].first)continue;
  bool ok=true;
  for(int t=0;t<2;t++){
   int ct=0;for(int i=0;i<len[t];i++){
    W q=M.data[t][i]&maskv[a].data[t][i];m.data[t][i]=q;ct+=__builtin_popcountll(q);
   }
   if(ct<(t?floor1:floor0)){ok=false;break;}
  }
  if(!ok)continue;selected.push_back(a);if(dfs(m,a+1,want-1))return true;selected.pop_back();
 }
 return false;
}
int main(int argc,char**argv){
 floor0=atoi(argv[4]);floor1=atoi(argv[5]);int m=atoi(argv[1]);cin>>r>>n>>N; assert(r==2);
 for(int t=0;t<r;t++){int j;cin>>low[t]>>j;nr[t]=j;vset[t]={0};
  for(int i=0;i<j;i++){int k;cin>>k;reg[t].push_back(k);int z=vset[t].size();for(int v=0;v<z;v++)vset[t].push_back(vset[t][v]^(1<<k));}}
 for(auto &x:pi_)cin>>x;for(int i=0;i<n;i++)cin>>aa[i];
 for(auto &x:hh)cin>>x;for(auto &x:gg)cin>>x;
 vector<bool> base(77);for(int i=0;i<N;i++){int j,s;cin>>j>>s;y.push_back(j);opt[j].resize(s);for(U &x:opt[j])cin>>x;}
 int seed=atoi(argv[2]);int use=atoi(argv[3]);mt19937 rng(seed);shuffle(y.begin(),y.end(),rng);
 stable_sort(y.begin(),y.end(),[](int i,int j){return opt[i].size()<opt[j].size();});for(int j:y){if(use>0){use--;base[j]=true;anchors.push_back(j);U chosen=opt[j][rng()%opt[j].size()];opt[j][0]=chosen;hh[j]^=chosen;}else for(U x:opt[j])labels.push_back({j,x});}
 maskv.resize(labels.size());Masks M;
 for(int t=0;t<2;t++){
  if(t==1){int old=floor1;floor1=0;if(!dfs(M,0,m-anchors.size()))return 0;selected.clear();best=0;first=false;floor1=old;}
  for(U v:vset[t]){if(!v)continue;U A=0;
   for(U w=v;w;w&=w-1)A^=aa[__builtin_ctz(w)];
   bool ok=true;X h=0;vector<X> ker;
   for(int sec=0;sec<2;sec++){
    Basis B;U d=A;
    for(int j=0;j<77;j++)if(__builtin_parity(gg[j]&v)==sec){
     X w=X(1)<<j;
     if(base[j]){if(__builtin_parity(hh[j]&v)){d^=pi_[j];h^=w;}}
     else{auto [q,b]=B.red(pi_[j]); if(!q)ker.push_back(b^w);else B.add(q,b^w);}
    }
    auto [q,b]=B.red(d);if(q){ok=false;break;}h^=b;
   }
   if(!ok)continue;
   for(int i=0;i<(1<<int(ker.size()));i++){if(i)h^=ker[__builtin_ctz(i)];cols[t].push_back(Col{v,h});}
  }
  len[t]=(cols[t].size()+63)/64;if(len[t]>K)return 0;
  for(int i=0;i<int(cols[t].size());i++){
   auto [v,h]=cols[t][i];M.data[t][i/64]|=1ULL<<(i%64);
   for(int l=0;l<int(labels.size());l++){
    auto [j,x]=labels[l];if(__builtin_parity((hh[j]^x)&v)==int(h>>j&1))maskv[l].data[t][i/64]|=1ULL<<(i%64);
   }
  }
 }
 dfs(M,0,m-anchors.size());
 cerr<<"m="<<m<<" best="<<best<<" cols="<<cols[0].size()<<","<<cols[1].size()<<" vars="<<labels.size()<<" examined="<<attempts<<" nodes="<<nodes<<" seconds="<<double(clock())/CLOCKS_PER_SEC<<endl;
}
