#include<bits/stdc++.h>
using namespace std;
double F[8][128][128];
struct action{int t,i;};
action A[8][128][128];
int strip(int v,int d){return d&~(v|(v<<1)|1);}
double f(int k,int v,int d){return F[k][v][strip(v,d)];}
int main(int argc,char**argv){
 assert(argc==2);int w=atoi(argv[1]);assert(w>=2 && w<=7);
 for(int k=7;k>=0;k--){
  for(int v=0;v<128;v++)for(int d=0;d<128;d++)F[k][v][d]=100;
  int count=0;
  bool changed=true;
  while(changed&&count++<500){
    changed=false;
    for(int v=0;v<(1<<k);v++)if(__builtin_popcount(v)<=w)
    for(int d=0;d<(1<<k);d++)if(d==strip(v,d)){
     double &z=F[k][v][d];
     auto upd=[&](double b,int t,int i){if(z>b){z=b;A[k][v][d]={t,i};changed=true;}};
     if(k==7&&!v&&!d)upd(0,0,0);
     for(int j=0;j<7;j++){
      int bit=1<<j;
      if(v&bit)upd(.5*(f(k,v^bit,d)+f(k,v^bit,d^bit)),1,j);
      if(d&bit&&((v<<2|2)&bit))upd(1+f(k,v,d^bit),2,j);
      if(!(v&bit)&&((v<<1|1)&bit)&&__builtin_popcount(v)<w&&j<=k)upd(1+f(max(k,j+1),v|bit,d),3,j);
     }
    }
  }
  assert(!changed);
  cerr<<w<<" "<<k<<" "<<count<<" "<<f(k,0,0)<<endl;
 }
 // Bellman inequalities for every admissible action in the stated model.
 int states=0,actions=0;
 for(int k=0;k<=7;k++)for(int v=0;v<(1<<k);v++)if(__builtin_popcount(v)<=w)
 for(int d=0;d<(1<<k);d++)if(d==strip(v,d)){
  ++states;double z=F[k][v][d];assert(z<100);
  auto check=[&](double b){assert(z<=b);++actions;};
  if(k==7&&!v&&!d)check(0);
  for(int j=0;j<7;j++){
   int bit=1<<j;
   if(v&bit)check(.5*(f(k,v^bit,d)+f(k,v^bit,d^bit)));
   if(d&bit&&((v<<2|2)&bit))check(1+f(k,v,d^bit));
   if(!(v&bit)&&((v<<1|1)&bit)&&__builtin_popcount(v)<w&&j<=k)check(1+f(max(k,j+1),v|bit,d));
  }
 }
 cout<<"scratch "<<w<<" states "<<states<<" actions "<<actions<<" row_paid "<<1+f(0,0,0)<<endl;
 set<tuple<int,int,int>> seen;
 function<void(int,int,int)> show=[&](int k,int v,int d){
  d=strip(v,d);
  if(!seen.emplace(k,v,d).second)return;
  auto [t,i]=A[k][v][d];
  cout<<"k "<<k<<" v "<<v<<" d "<<d<<" f "<<f(k,v,d)<<" t "<<t<<" i "<<i+1<<endl;
  int b=1<<i;
  if(t==1){show(k,v^b,d);show(k,v^b,d^b);}
  else if(t==2)show(k,v,d^b);
  else if(t==3)show(max(k,i+1),v|b,d);
 };
 show(0,0,0);
}
