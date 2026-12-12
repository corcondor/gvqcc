#include <bits/stdc++.h>
using namespace std;
using P=array<int,5>;
P a[120]; int n[120][10], good[11][120],cnt[11],words[11][128],word[128],seq[7],J[10],answers,seen;
pair<int,int> edges[10];
bool member[11][128];

int Hg[250][4];int SIZE;
bool solved[250];int assignv[11];
bool solve(int j,int active){
 int f=-1,z=-1;
 for(int t=0;t<4;t++){
  int x=Hg[j][t],m=x&active,b=0;
  for(int r=x^m;r;r&=r-1)b^=assignv[__builtin_ctz(r)];
  if(!m){if(b)return false;continue;}
  if(!(m&(m-1))){f=__builtin_ctz(m);z=b;break;}
  for(int r=m;r;r&=r-1){
   int i=__builtin_ctz(r);
   if(f<0||cnt[i]<cnt[f])f=i;
  }
 }
 if(f<0)return true;
 if(z>=0&&!member[f][z])return false;
 for(int i=0;i<(z>=0?1:cnt[f]);i++){
  assignv[f]=z<0?words[f][i]:z;
  if(solve(j,active^(1<<f)))return true;
 }
 return false;
}
void report(int j){
 cout<<"{\"masks\":["<<Hg[j][0]<<","<<Hg[j][1]<<","<<Hg[j][2]<<","<<Hg[j][3]<<"],\"edges\":[";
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
  if(solve(j,2047)){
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
 cin>>SIZE;assert(SIZE<=250);for(int i=0;i<SIZE;i++)for(int&z:Hg[i])cin>>z;assert(cin);f(0);cerr<<"total "<<seen<<" answer bits "<<answers<<endl;
}
