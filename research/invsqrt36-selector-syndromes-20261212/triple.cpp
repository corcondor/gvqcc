#include <bits/stdc++.h>
using namespace std;
using P=array<int,5>;
P a[120]; int n[120][10], good[11][120],cnt[11],words[11][128],word[128],seq[7],J[10],answers,seen;
pair<int,int> edges[10];
bool member[11][128];


int Hg[][3]={{120,390,771}};
constexpr int SIZE=1;
bool solved[SIZE];int assignv[11];
bool solve(int m,int n,int r,int mm=0,int nn=0,int rr=0){
 if(!m&&mm)return false;
 if(!n&&nn)return false;
 if(!r&&rr)return false;
 if(!m&&!n&&!r)return true;
 int f=-1,z=-1;
 for(int k=1;k<8;k++){
  int u=((k&1)?m:0)^((k&2)?n:0)^((k&4)?r:0);
  int v=((k&1)?mm:0)^((k&2)?nn:0)^((k&4)?rr:0);
  if(!u&&v)return false;
  if(__builtin_popcount(u)==1){f=__builtin_ctz(u);z=v;break;}
 }
 if(f<0)for(int i=0;i<=10;i++)if(((m|n|r)>>i&1)&&(f==-1||cnt[i]<cnt[f]))f=i;
 if(z>=0&&!member[f][z])return false;
 int x=m&(1<<f),y=n&(1<<f),w=r&(1<<f);
 for(int j=0;j<(z>=0?1:cnt[f]);j++){
  int v=z>=0?z:words[f][j];
  assignv[f]=v;
  if(solve(m^x,n^y,r^w,mm^(x?v:0),nn^(y?v:0),rr^(w?v:0)))return true;
 }
 return false;
}
void report(int j){
 cout<<"{\"masks\":["<<Hg[j][0]<<","<<Hg[j][1]<<","<<Hg[j][2]<<"],\"edges\":[";
 for(int k=0;k<7;k++)cout<<(k?",":"")<<"["<<edges[seq[k]].first<<","<<edges[seq[k]].second<<"]";
 cout<<"],\"words\":[";
 for(int k=0;k<11;k++)cout<<(k?",":"")<<assignv[k];
 cout<<"]}"<<endl;
}
void check(){
 seen++;
 for(int i:{3,4,6,7,2,1,0,8,9,10,5}){
  int r=0;
  for(int w=0;w<128;w++){
    bool m=good[i][word[w]];
    member[i][w]=m; words[i][r]=w;r+=m;
  }
  if(!r)return;
  cnt[i]=r;
 }

 words[5][0]=0;cnt[5]=1;
 memset(member[5],0,128);member[5][0]=1;
 for(int j=0;j<SIZE;j++)if(!solved[j]){
  for(int k=0;k<11;k++)assignv[k]=words[k][0];
  if(solve(Hg[j][0],Hg[j][1],Hg[j][2])){
   report(j);solved[j]=true;answers++;
  }
 }
}
void f(int dep){
 if(answers==SIZE)return;
 if(dep==7){check();return;}
 for(int e=0;e<10;e++){
  if(dep&&seq[dep-1]>e&&!(J[e]&J[seq[dep-1]]))continue;
  seq[dep]=e;
  for(int i=0;i<(1<<dep);i++)word[i+(1<<dep)]=n[word[i]][e];
  f(dep+1);
 }
}
int main(){
 P u={0,1,2,3,4};int d=0;map<P,int>M;
 do{M[u]=d;a[d++]=u;}while(next_permutation(u.begin(),u.end()));
 int k=0;
 for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)edges[k]={i,j},J[k++]=(1<<i)|(1<<j);
 for(int j=0;j<120;j++)for(int e=0;e<10;e++){
   u=a[j];swap(u[edges[e].first],u[edges[e].second]);n[j][e]=M[u];
 }
 for(int i=0;i<11;i++){
   P x,y;for(int &v:x)cin>>v;for(int&v:y)cin>>v;
   for(int j=0;j<120;j++){bool b=true;for(int k=0;k<5;k++)b&=x[a[j][k]]==y[k];good[i][j]=b;}
 }
 assert(cin);f(0);cerr<<"total "<<seen<<" answer bits "<<answers<<endl;
}
