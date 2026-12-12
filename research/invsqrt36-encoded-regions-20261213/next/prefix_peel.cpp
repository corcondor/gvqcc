#include<bits/stdc++.h>
using namespace std;
struct Base{
 int r[13]={},n=0;
 int red(int v){while(v&&r[__builtin_ctz(v)])v^=r[__builtin_ctz(v)];return v;}
 void add(int v){if(int z=red(v))r[__builtin_ctz(z)]=z,n++;}
 int all(int* a){int l=1;a[0]=0;for(int v:r)if(v){for(int i=0;i<l;i++)a[i+l]=a[i]^v;l*=2;}return l;}
 int solve(int*b){
  if(r[12])return 0;
  int n=1;b[0]=0;
  for(int j=0;j<12;j++)if(!r[j]){
   for(int i=0;i<n;i++)b[n+i]=b[i]^(1<<j);n*=2;
  }
  for(int j=11;j>=0;j--)if(r[j])for(int i=0;i<n;i++)b[i]^=__builtin_parity((b[i]|4096)&r[j])<<j;
  return n;
 }
};
struct Pair{
 Base img;int src[12]={},ker[12]={};int k=0;
 void add(int x,int bit){
  while(x){
   int l=__builtin_ctz(x);
   if(!img.r[l]){img.r[l]=x;img.n++;src[l]=bit;return;}
   x^=img.r[l];bit^=src[l];
  }
  ker[k++]=bit;
 }
 int pre(int x){int z=0;while(x){int l=__builtin_ctz(x);if(!img.r[l])return -1;x^=img.r[l];z^=src[l];}return z;}
};
int M[8],n[8],dims[]={10,10,9,8,7};
using State=array<array<int,10>,5>;using Row=array<int,10>;
int eval(const Row& r,int m){int z=0;while(m){z^=r[__builtin_ctz(m)];m&=m-1;}return z;}
long long nodes[14],choices[14],full[14];
int shards=4,part=0;int allowed=1; int limit=3;bool found=false;
int path[13][3];
void go(State& x,int t){
 ++nodes[t];
 Pair pairs[5][5];int d[5][5];
 for(int a=0;a<5;a++)for(int b=a+1;b<5;b++){
  int cap=0;for(int k=0;k<8;k++)if(((M[k]>>a)^(M[k]>>b))&1)cap+=n[k];
  Pair& p=pairs[a][b];
  for(int j=0;j<dims[b];j++)p.add(x[a][j]^x[b][j],1<<j);
  if(cap<p.img.n)return;
  d[a][b]=cap-p.img.n;
 }


 if(t>=1)for(int r:{0,4,3,1,2}){
  Base C[8],F[8];int closed[5]={};
  for(int k=0;k<8;k++)if(n[k]){
   int firstsz=20,first=-1;
   for(int j=0;j<5;j++)if(((M[k]>>j)^(M[k]>>r))&1){
    int a=min(j,r),b=max(j,r);
    if(d[a][b])continue;
    Pair& p=pairs[a][b];
    if(p.img.n<firstsz)first=j,firstsz=p.img.n;
    closed[j]|=1<<k;
    for(int z=0;z<p.k;z++)F[k].add(p.ker[z]);
   }
   if(first<0)continue;
   int v[512];Pair &P=pairs[min(first,r)][max(first,r)];int sz=P.img.all(v);
   for(int u=1;u<sz;u++){
    bool ok=true;for(int j=0;j<5;j++)if((closed[j]>>k&1)&&pairs[min(r,j)][max(r,j)].img.red(v[u])){ok=false;break;}
    if(ok)C[k].add(v[u]);
   }
   if(C[k].n<n[k])return;
  }
  for(int j=0;j<5;j++)if(closed[j]){
   int dim=dims[max(r,j)];int cap=pairs[min(r,j)][max(r,j)].img.n;
   Base a; 
   for(int k=0;k<8;k++)if(closed[j]>>k&1){
    for(int v:C[k].r)if(v)a.add(v);
    Base fr=F[k];int q=fr.n;
    for(int l=0;l<dim;l++)fr.add(1<<l);
    if(fr.n-q<n[k])return;
   }
   if(a.n<cap)return;
   // For each proper subcollection, the sum of direction spaces must accommodate selected columns.
   for(int z=(closed[j]-1)&closed[j];z;z=(z-1)&closed[j]){
    if(! (z&(z-1)))continue;
    int cnt=0;Base uni;
    for(int q=z;q;q&=q-1){int k=__builtin_ctz(q);cnt+=n[k];for(int v:C[k].r)if(v)uni.add(v);}
    if(uni.n<cnt)return;
   }
  }
 }
 ++full[t];
 if(t==13){
  cout<<"FOUND"<<endl;for(auto&a:path)cout<<a[0]<<" "<<a[1]<<" "<<a[2]<<endl;
  found=true;return;
 }
 if(t==limit)return;
 for(int k=0;k<8;k++)if(n[k]){
  int m=M[k];Base only;
  for(int i=1;i<5;++i)if(m>>i&1)for(int a=0;a<dims[i];a++)only.add(x[i][a]);
  int vs[4096];int l=0;Base B;Base *minb=nullptr;
  for(int a=0;a<5;a++)for(int b=a+1;b<5;b++)if((((m>>a)^(m>>b))&1)&&d[a][b]==0){
   Pair &p=pairs[a][b];int c=(m>>a&1)?a:b;
   if(!minb||p.img.n<minb->n)minb=&p.img;
   for(int z=0;z<p.k;z++)B.add(eval(x[c],p.ker[z]));
  }
  assert(minb);l=minb->all(vs);
  for(int j=1;j<l;j++){
   int v=vs[j];Base E=B;E.add(v);
   bool ok=1;
   for(int a=0;a<5&&ok;a++)for(int b=a+1;b<5;b++)if((((m>>a)^(m>>b))&1)&&d[a][b]==0){
    Pair &p=pairs[a][b];int c=(m>>a&1)?a:b;
    int u=p.pre(v);if(u<0){ok=false;break;}
    E.add(eval(x[c],u)|4096);
   }
   if(!ok)continue;
   Base rel=only;rel.add(v);
   for(int i=0;i<12;i++)if(!rel.r[i])E.add(1<<i);
   int ls[4096];int h=E.solve(ls);
   for(int q=0;q<h;q++){
    int z=ls[q]; if(t==0 && (allowed++%shards!=part))continue;State y=x;
    for(int i=1;i<5;i++)if(m>>i&1)for(int a=0;a<dims[i];a++)if(__builtin_parity(x[i][a]&z))y[i][a]^=v;
    path[t][0]=k;path[t][1]=v;path[t][2]=z;
    n[k]--;choices[t]++;go(y,t+1);n[k]++;
    if(found)return;
   }
  }
 }
}
int main(int argc,char**argv){
 assert(argc==4);limit=atoi(argv[1]);shards=atoi(argv[2]);part=atoi(argv[3]);allowed=0;for(int& x:M)cin>>x;for(int& x:n)cin>>x;
 State st;for(auto& r:st)for(int&x:r)cin>>x;
 assert(cin && limit==13 && part>=0 && part<shards);go(st,0);
 for(int i=0;i<=limit;i++)cerr<<i<<" "<<nodes[i]<<" "<<full[i]<<" "<<choices[i]<<endl;
}
