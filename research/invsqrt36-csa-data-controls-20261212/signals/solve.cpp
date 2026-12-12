#include <bits/stdc++.h>
using namespace std;
using P=array<int,5>;
int edges[10][2],permNext[120][10],seq[7];vector<int> choices[10];
vector<int> rows[10][120];
int acts[10][120];int delta[10][7],pref[10][7],act[10][7],w[10];
vector<vector<int>> states;long long calls[12],full;
bool systemok(int low,int k,int mask){
 int D[21]={};
 for(int j=9;j>=low;j--)if(mask>>j&1){
  int e=seq[k],test=(1<<edges[e][0])|(1<<edges[e][1]);
  for(int r:rows[j][pref[j][k]]){
   
   int x=(r>>5)<<4 | (r&15); // 4 independent C + 16 other data
   if((w[j]>>k&1)&&__builtin_parity(test&r))x|=1<<20;
   while(x){
    int b=__builtin_ctz(x);
    if(b==20)return false;
    if(!D[b]){D[b]=x;break;}
    x^=D[b];
   }
  }
 }
 return true;
}
bool solve(int low,int id){
 calls[low+1]++;
 if(low<0){
  if(++full<200){cout<<"solution "<<id<<" ";for(int e:seq)cout<<e;cout<<" words";for(int z:w)cout<<" "<<z;cout<<endl;}
  return true;
 }
 for(int y:choices[low]){
  w[low]=y;int m=0;bool ok=true;
  for(int k=0;k<7;k++){
    int e=seq[k];
    pref[low][k]=m;
    int a=(acts[low][m]>>e)&1;
    delta[low][k]=(low==9?0:delta[low+1][k])|((a&(y>>k))<<low);
    act[low][k]=(low==9?0:act[low+1][k])|(a<<low);
    if(y>>k&1)m=permNext[m][e];
    int d=delta[low][k];
    if(!d)continue;
    bool possible=false;
    for(int z:states[id])if(!(d&~z)){
      if((z&act[low][k])==d||(!(z&512)&&systemok(low,k,z))){possible=true;break;}
    }
    if(!possible){ok=false;break;}
  }
  if(ok&&solve(low-1,id))return true;
 }
 return false;
}
int main(int argc,char**argv){
 map<P,int>lookup;P p={0,1,2,3,4};int h=0;
 do{lookup[p]=h++;}while(next_permutation(p.begin(),p.end()));
 h=0;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)edges[h][0]=i,edges[h++][1]=j;
 int nw,ns;cin>>nw>>ns;states.resize(nw,vector<int>(ns));for(auto&z:states)for(auto&x:z)cin>>x;
 for(int j=0;j<10;j++){
  int n;cin>>n;vector<int>R(n);for(auto&x:R)cin>>x;
  for(auto [s,m]:lookup){
   for(int v:R){
    int a=v&~31;
    for(int i=0;i<5;i++)a|=((v>>s[i])&1)<<i;
    assert(!__builtin_parity(a&31));
    rows[j][m].push_back(a);
    for(int k=0;k<10;k++)acts[j][m]|=(((a>>edges[k][0])^(a>>edges[k][1]))&1)<<k;
   }
   for(int k=0;k<10;k++){
    P a=s;swap(a[edges[k][0]],a[edges[k][1]]);permNext[m][k]=lookup[a];
   }
  }
 }
 assert(cin);ifstream F(argv[1]);string s;int cnt=0;
 while(F>>s){
  assert(s.size()==7);cnt++;
  for(int i=0;i<7;i++)seq[i]=s[i]-48;
  for(int j=0;j<10;j++){
   F>>s;choices[j].clear();int u=0;
   for(char x:s)if(x==','){choices[j].push_back(u);u=0;}else u=u*10+x-48;
  }
  for(int id=0;id<nw;id++)solve(9,id);
 }
 cout<<"tapes "<<cnt<<" viable "<<full<<" nodes";for(auto m:calls)cout<<" "<<m;cout<<endl;
}
