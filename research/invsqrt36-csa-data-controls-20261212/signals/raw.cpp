#include <bits/stdc++.h>
using namespace std;
using P=array<int,5>;
P labels[120];int permNext[120][10], good[11][120],nWords[11],words[11][128],word[128],seq[7],J[10],seen;
pair<int,int> edges[10];
void check(){
 seen++;
 for(int i:{9,4,3,6,7,2,1,0,8,5}){
  int r=0;
  for(int w=0;w<128;w++)if(good[i][word[w]])words[i][r++]=w;
  if(!r)return;
  nWords[i]=r;
 }
 for(int e:seq)cout<<e;
 for(int i=0;i<10;i++){cout<<" ";for(int j=0;j<nWords[i];j++)cout<<words[i][j]<<",";}
 cout<<"\n";
}
void search(int dep){
 if(dep==7){check();return;}
 for(int e=0;e<10;e++){

  seq[dep]=e;
  for(int i=0;i<(1<<dep);i++)word[i+(1<<dep)]=permNext[word[i]][e];
  search(dep+1);
 }
}
int main(){
 P u={0,1,2,3,4};int d=0;map<P,int>M;
 do{M[u]=d;labels[d++]=u;}while(next_permutation(u.begin(),u.end()));
 int k=0;
 for(int i=0;i<5;i++)for(int j=i+1;j<5;j++)edges[k]={i,j},J[k++]=(1<<i)|(1<<j);
 for(int j=0;j<120;j++)for(int e=0;e<10;e++){
   u=labels[j];swap(u[edges[e].first],u[edges[e].second]);permNext[j][e]=M[u];
 }
 for(int i=0;i<11;i++){
   P x,y;for(int &v:x)cin>>v;for(int&v:y)cin>>v;
   for(int j=0;j<120;j++){bool b=true;for(int k=0;k<5;k++)b&=x[labels[j][k]]==y[k];good[i][j]=b;}
 }
 assert(good[10][0]);search(0);cerr<<"total "<<seen<<endl;}