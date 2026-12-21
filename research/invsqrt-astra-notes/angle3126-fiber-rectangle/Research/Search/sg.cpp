#include<bits/stdc++.h>
using namespace std;
using U=uint64_t;const int nmax=1500;
U z[nmax],vc[80][40],m[80],yA[25]; unsigned pi0[80];int nk[80],n;
int r[54],nr,extra[12],extraN,cells[40];U qs[40][40];int nqc[40],idx[40];
long stats[10];
unsigned pre[80][nmax];
inline int pop(U x){return __builtin_popcountll(x);}
inline int par(U x){return __builtin_parityll(x);}
inline int low(U x){return __builtin_ctzll(x);}
int avail[nmax];unsigned K[nmax][40];
void join(U x,U w,unsigned g){
 int len=24+extraN;
 int zc[40];
 for(int j=0;j<len;j++){
  int y=cells[j];unsigned t=0;
  int v=j>=24||((g>>j)&1);
  for(int l=0;l<nk[y];l++)t|=unsigned(!par(vc[y][l]&x)&&par(vc[y][l]&w)==v)<<l;
  if(!t)return;zc[j]=t;idx[j]=j;
 }
 ++stats[4];sort(idx,idx+len,[&](int i,int j){return pop(zc[i])<pop(zc[j]);});
 int m=0;
 for(int i=0;i<n;i++){
  int h=0;
  for(;h<len;h++){int j=idx[h];unsigned t=zc[j]&pre[cells[j]][i];if(!t)break;K[i][h]=t;}
  if(h==len)avail[m++]=i;
 }
 stats[5]+=m;
 for(int h=0;h<m;h++)for(int b=0;b<h;b++){
  int i=avail[h],j=avail[b];unsigned M[40];int t=0;
  for(;t<len;t++)if(!(M[t]=K[i][t]&K[j][t]))break;
  if(t!=len)continue;
  ++stats[6];
  for(int a=0;a<b;a++){
   int k=avail[a];
   if(!((z[i]^z[j]^z[k])>>20))continue;
   for(t=0;t<len;t++)if(!(M[t]&K[k][t]))break;
   if(t!=len)continue;
   ++stats[7];
   cout<<x<<' '<<w<<' '<<i<<' '<<j<<' '<<k<<' '<<len;
   for(int j=0;j<len;j++)cout<<' '<<cells[j]<<" 0";cout<<endl;
  }
 }
}
void eval(unsigned g,U xe){
 ++stats[0];if(pop(g)+extraN<15)return;
 ++stats[1];
 unsigned Y[25]={};U A[25];U list[10];int l=0;
 for(int j=0;j<extraN;j++){
  int y=extra[j];unsigned e=pi0[y]&~g;U z=m[y];
  while(e){int k=low(e);if(!Y[k]){Y[k]=e;A[k]=z;break;}e^=Y[k];z^=A[k];}
  if(!e)list[l++]=z;
 }
 if(l<=1)return;
 ++stats[2];U x=xe;
 for(unsigned t=g;t;t&=t-1)x^=m[yA[low(t)]];
 for(int j=0;j<24;j++)cells[j]=yA[j];
 for(int j=0;j<extraN;j++)cells[24+j]=extra[j];
 // list components missing yA correction. Recalculate using corrected m values.
 U b[25]={};l=0;memset(Y,0,sizeof(Y));
 for(int j=0;j<extraN;j++){
  int y=extra[j];unsigned e=pi0[y]&~g;U z=m[y];
  for(unsigned t=pi0[y]&g;t;t&=t-1)z^=m[yA[low(t)]];
  while(e){int k=low(e);if(!Y[k]){Y[k]=e;b[k]=z;break;}e^=Y[k];z^=b[k];}
  if(!e)list[l++]=z;
 }
 U w=0;for(int i=1;i<(1<<l);i++){w^=list[low(i)];if(w&&w<(w^x)){stats[3]++;join(x,w,g);}}
}
void rec(int d,int i,unsigned g,U x){
 if(d==extraN){eval(g,x);return;}
 for(int a=i;a<=nr+d-extraN;a++){
  int y=extra[d]=r[a];
  rec(d+1,a+1,g^pi0[y],x^m[y]);
  if(d==0){cerr<<"row "<<a<<" ";for(auto s:stats)cerr<<s<<" ";cerr<<clock()*1e-6<<endl;}
 }
}
int main(int argc,char**argv){
 if(argc!=2||atoi(argv[1])<1||atoi(argv[1])>8)return 2;
 if(!(cin>>n)||n<1||n>nmax)return 2;for(int j=0;j<n;j++)cin>>z[j];
 for(int i=0;i<76;i++){
  if(!(cin>>nk[i])||nk[i]<0||nk[i]>32)return 2;
  for(int j=0;j<nk[i];j++)cin>>vc[i][j];
  for(int a=0;a<n;a++)for(int j=0;j<nk[i];j++)pre[i][a]|=unsigned(!par(vc[i][j]&z[a]))<<j;
 }
 set<int> sy;for(auto &a:yA){cin>>a;sy.insert(a);}for(int i=0;i<25;i++){int v;cin>>v;}
 for(int i=0;i<77;i++){int j;cin>>j>>m[i]>>pi0[i];if(!sy.count(i))r[nr++]=i;}
 extraN=atoi(argv[1]);rec(0,0,0,0);
}
