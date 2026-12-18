#include<bits/stdc++.h>
using namespace std;
using A=array<vector<int>,20>;
constexpr int N=16384;
int G[14],D[14],old[20],Y[10][10],gp[N],dp[N];
vector<int> opts[1024];
long long calls,sols;
int eval(int m,int s){
 int p=0;for(int i=0;i<14;i++)if((m>>i&1)&&((s>>i&1)^__builtin_parity(p&G[i])))p|=1<<i;
 return dp[p];}
bool filter(A&state, bool show=false){
 while(true){
 bool change=false;
 for(int i=0;i<10;i++) for(int j=0;i+j<10;j++){
 auto& a=state[i];auto& b=state[j+10];
 if(a.empty()||b.empty())return false;
 const int y=Y[j][i];
 static int seenA[N],seenB[N],tick=0;tick++;
 if(a.size()*b.size()<5000){
 for(int m:a)for(int s:b)if(eval(m,s)==y)seenA[m]=seenB[s]=tick;
 }else{
 static int has[N];
 for(int s:b)has[s]=tick;
 for(int m:a)for(int p:opts[y])if((p&m)==p){
  int v=(p^gp[p])&m,rem=N-1-m;
  int z=rem;
  do{if(has[v|z]==tick)seenA[m]=seenB[v|z]=tick;if(!z)break;z=(z-1)&rem;}while(1);
 }
 }
 auto na=remove_if(a.begin(),a.end(),[&](int x){return seenA[x]!=tick;});
 if(na!=a.end()){change=true;a.erase(na,a.end());if(a.empty())return false;}
 auto nb=remove_if(b.begin(),b.end(),[&](int x){return seenB[x]!=tick;});
 if(nb!=b.end()){change=true;b.erase(nb,b.end());if(b.empty())return false;}
 }
 if(show){for(auto &v:state)cerr<<v.size()<<" ";cerr<<endl;}
 if(!change)return true;
 }
}

int duals[31];
array<int,10> Mnow;
struct RB{
 int b[14]{},r[14]{};
 bool test(int p,int out){
  while(p){
   int j=__builtin_ctz(p);
   if(!b[j]){b[j]=p;r[j]=out;return true;}
   p^=b[j];out^=r[j];
  }
  return out==0;
 }
};
int eout[10][10]{};
long long dataonly[3]{},buckets[6]{},total;
string key;
set<vector<int>>found;
void emit(A&state,int j,RB a,RB b,bool va,bool vb){
 if(j==10){
  total++;
  dataonly[0]+=va;dataonly[1]+=vb;dataonly[2]+=va&&vb;
  vector<int> ks;
  for(int k:duals){
   int x=0;
   for(int i=k;i;i&=i-1)x^=Mnow[__builtin_ctz(i)];
   if(!x)ks.push_back(k);
  }
  if(ks.size()<3)return;
  buckets[__builtin_popcount(ks.size())]++;
  ks.push_back(va);ks.push_back(vb);
  if(found.count(ks))return;
  found.insert(ks);
  cout<<key<<" "<<va<<vb<<" ";for(int v:ks)cout<<v<<",";cout<<"  ";
  for(int x:Mnow)cout<<x<<" ";cout<<"   ";for(int h=10;h<20;h++)cout<<state[h][0]<<" ";cout<<endl;
  return;
 }
 for(int m:state[j]){
  Mnow[j]=m;
  RB aa=a,bb=b;bool v0=va,v1=vb;
  for(int h=0;h+j<10&&(v0||v1);h++){
   int s=state[h+10][0],p=0;
   for(int i=0;i<14;i++)if((m>>i&1)&&((s>>i&1)^__builtin_parity(p&G[i])))p|=1<<i;
   int x=eout[h][j];
   if(v0&&!aa.test(p,x&1))v0=false;
   if(v1&&!bb.test(p,x>>1&1))v1=false;
  }
  emit(state,j+1,aa,bb,v0,v1);
 }
}
void dfs(A state){
 if(!filter(state,false))return;calls++;
 int k=-1;for(int j=10;j<20;j++) if(state[j].size()>1&&(k<0||state[k].size()>state[j].size()))k=j;
 if(k<0){
  sols++;
  emit(state,0,RB{},RB{},true,true);return;
 }
 for(int x:state[k]){A next=state;next[k]={x};dfs(move(next));}
}
int main(){for(int&x:G)cin>>x;for(int&x:D)cin>>x;for(int&x:old)cin>>x;
for(int j=0;j<10;j++)for(int i=0;i+j<10;i++)cin>>Y[j][i];

int X[10]={0x2a6,1,2,4,8,16,64,32,128,256};
for(int j=0;j<10;j++)for(int i=0;i+j<10;i++)eout[j][i]=Y[j][i]^X[j];
for(int j=1;j<32;j++)for(int k=0;k<5;k++)if((j>>k)&1)duals[j-1]^=array<int,5>{30,45,75,390,645}[k];
auto solve=[&](){
 memset(gp,0,sizeof gp);memset(dp,0,sizeof dp);
 for(auto &h:opts)h.clear();
for(int p=0;p<N;p++){
 for(int i=0;i<14;i++){gp[p]|=__builtin_parity(p&G[i])<<i;if(p>>i&1)dp[p]^=D[i];}
 opts[dp[p]].push_back(p);
}

A state; for(auto&v:state){v.resize(N);iota(v.begin(),v.end(),0);}
dfs(state);
};
vector<pair<int,int>> vv;
for(int i=0;i<14;i++)for(int j=0;j<i;j++)vv.emplace_back(i,j);
for(int i=0;i<14;i++)for(int j=0;j<14;j++)if(i!=j)vv.emplace_back(i+14,j);
auto flip=[&](int c){if(c==-1)return;auto [i,j]=vv[c];if(i<14)G[i]^=1<<j;else D[i-14]^=D[j];};
key="original";solve();
int sz=vv.size(),start=0,stop=sz;cin>>start>>stop;
for(int i=start;i<stop;i++){
 flip(i);
 int top=min(i,91);
 for(int j=-1;j<top;j++){
  flip(j);key=to_string(i)+"_"+to_string(j);solve();flip(j);
 }
 flip(i);
 if(i%5==0)cerr<<i<<" "<<calls<<" calls "<<sols<<" sols "<<total<<" configs "<<dataonly[0]<<","<<dataonly[1]<<","<<dataonly[2]<<" V0,V1,both"<<endl;
}
cerr<<calls<<" calls "<<sols<<" sols "<<total<<" configs "<<dataonly[0]<<","<<dataonly[1]<<","<<dataonly[2]<<" V0,V1,both"<<endl;
}
