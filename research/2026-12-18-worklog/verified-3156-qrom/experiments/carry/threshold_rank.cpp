#include<bits/stdc++.h>
using namespace std;
int pq[128][128],len[128],st[128];
uint64_t ph[128];int tours[8],wins[8];
bool findmap(int n){
 if(n==128)return true;
 for(int j=0;j<len[n];j++){
  int t=pq[n][j];bool ok=1;
  for(int i=0;i<n;i++){
   st[n+i]=st[i]^t;
   if(!(ph[n+i]>>st[n+i]&1)){ok=0;break;}
  }
  if(ok&&findmap(n*2))return true;
 }
 return false;
}
vector<int> T[128];
bool check(const vector<int>&P){
 tours[P.size()]++;
 for(int m=0;m<128;m++){
  ph[m]=0;len[m]=0;
  for(int x:T[m]){
   int w=0;for(int z:P)w=w*2+__builtin_parity(x&z);
   if(!(ph[m]>>w&1))pq[m][len[m]++]=w;
   ph[m]|=1ull<<w;
  }
 }
 st[0]=0;
 if(!findmap(1))return false;
 if(++wins[P.size()]<=5){cout<<"solution ";for(int p:P)cout<<p<<" ";cout<<endl;}
 return true;
}
void walk(int back,int pivot,vector<int>&P,int depth){
 if(int(P.size())==depth){check(P);return;}
 for(int lead=pivot;lead<7;lead++){
  if(7-lead<depth-int(P.size()))continue;
  for(int v=(1<<lead);v<(2<<lead);v++){
   if(v&back)continue;
   P.push_back(v);
   walk(back|(1<<lead),lead+1,P,depth);
   P.pop_back();
  }
 }
}
int main(){
 for(int i=0;i<128;i++){int n;cin>>n;while(n--){int m;cin>>m;T[i].push_back(m);}}
 vector<int> P;
 assert(T[0].size()==1 && T[0][0]==0);
 for(int d=5;d>=1;d--){
  walk(0,0,P,d);
  cout<<"d "<<d<<" tests "<<tours[d]<<" hits "<<wins[d]<<endl;
  if(wins[d])break;
 }
 assert(tours[4]==11811 && !wins[4] && wins[3]>0);
}
