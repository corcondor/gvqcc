#include <bits/stdc++.h>
using namespace std;
using P=array<int,5>;
P a[120]; int n[120][10], good[11][120],cnt[11],words[11][128],word[128],seq[7],J[10],answers,seen;
pair<int,int> edges[10];
bool member[11][128];

int Hg[][2]={{0,0},{30,0},{739,0},{30,739},{120,771},{51,390},{120,390},{51,408},{102,816},{390,816},{480,816},{390,771},{30,51},{51,0},{816,0}};
constexpr int SIZE=sizeof(Hg)/sizeof(Hg[0]);
bool solved[SIZE];int assignv[11];
bool solve(int m,int n,int mm=0,int nn=0){
 if(!m&&mm)return false;
 if(!n&&nn)return false;
 if(!m&&!n)return true;
 int f=-1,z=-1;
 if(!(m&(m-1))&&m)f=__builtin_ctz(m),z=mm;
 else if(!(n&(n-1))&&n)f=__builtin_ctz(n),z=nn;
 else if(m!=n&&__builtin_popcount(m^n)==1)f=__builtin_ctz(m^n),z=nn^mm;
 else for(int i=0;i<=10;i++)if(((m|n)>>i&1)&&(f==-1||cnt[i]<cnt[f]))f=i;
 if(z>=0&&!member[f][z])return false;
 int x=m&(1<<f),y=n&(1<<f);
 for(int j=0;j<(z>=0?1:cnt[f]);j++){
  int v=z>=0?z:words[f][j];
  assignv[f]=v;
  if(solve(m^x,n^y,mm^(x?v:0),nn^(y?v:0)))return true;
 }
 return false;
}
void report(int j){
 cout<<"{\"masks\":["<<Hg[j][0]<<","<<Hg[j][1]<<"],\"edges\":[";
 for(int k=0;k<6;k++)cout<<(k?",":"")<<"["<<edges[seq[k]].first<<","<<edges[seq[k]].second<<"]";
 cout<<"],\"words\":[";
 for(int k=0;k<11;k++)cout<<(k?",":"")<<assignv[k];
 cout<<"]}"<<endl;
}
void check(){
 seen++;
 for(int i:{3,4,6,7,2,1,0,8,9,10,5}){
  int r=0;
  for(int w=0;w<64;w++){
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
  if(solve(Hg[j][0],Hg[j][1])){
   report(j);solved[j]=true;answers++;
  }
 }
}
void f(int dep){
 if(answers==SIZE)return;
 if(dep==6){check();return;}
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
