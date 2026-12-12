#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
int main(){
 int n,l,k,t; cin>>n>>l>>k>>t;cin.get(); // #blocks, #basis vectors, #targets, mode
 vector<vector<U>> b(l+k,vector<U>(n));
 for(auto&v:b)cin.read((char*)v.data(),n*8);
 vector<vector<U>> x;
 vector<int> piv;
 vector<U> one(n,~0ULL);
 auto gen=[&](auto&& self,int j,int d,const vector<U> &row)->void{
   if(!d){x.push_back(row);return;}
   for(int i=j;i<=l-d;i++){
    vector<U> u(n);
    for(int p=0;p<n;p++)u[p]=row[p]&b[i][p];
    self(self,i+1,d-1,u);
   }
 };
 for(int h=0;h<=t;h++)gen(gen,0,h,one);
 int m=x.size();
 for (int i=l;i<l+k;i++)x.push_back(b[i]);
 int r=0;
 auto add=[&](U* __restrict a,U* __restrict c,int s){for(int j=s;j<n;j++)a[j]^=c[j];};
 constexpr int sz=8;
 vector<vector<U>> tab(1<<sz,vector<U>(n));
 for (int p=0;p<n*64&&r<m;p+=sz){
   int word=p/64,off=p%64,mask=0,old=r;
   for(int i=r;i<m&&mask<255;++i){
    int v=((x[i][word]>>off)&255);
    if(!v) continue;
    for(int j=old;j<r;++j){
      int bit=__builtin_ctz((x[j][word]>>off)&255);
      if(v>>bit&1){add(x[i].data(),x[j].data(),word); v=(x[i][word]>>off)&255;}
    }
    if(!v)continue;
    int bit=__builtin_ctz(v);
    for(int j=old;j<r;j++) if(x[j][word]>>(off+bit)&1)add(x[j].data(),x[i].data(),word);
    piv.push_back(p+bit);swap(x[i],x[r++]);mask|=1<<bit;
   }
   for(int j=old;j<r;++j){
    int bit=__builtin_ctz((x[j][word]>>off)&255);
    for(int v=0;v<(1<<(j-old));++v){
      int s=0;for(int f=old;f<j;f++)if(v>>(f-old)&1)s|=1<<__builtin_ctz((x[f][word]>>off)&255);
      auto &z=tab[s|(1<<bit)],&y=tab[s],&w=x[j];
      for(int u=word;u<n;u++)z[u]=y[u]^w[u];
    }
   }
   for(int i=r;i<x.size();i++){
     int v=(x[i][word]>>off)&mask;
     if(v)add(x[i].data(),tab[v].data(),word);
   }
 }

 cerr<<"rank "<<r<<"/"<<m<<endl;
 vector<vector<U>> duals;
 vector<int> types;
 for(int idx=0;idx<n*64 && (int)duals.size()<k;idx++){
   int type=0;
   for(int j=0;j<k;j++)type|=((x[m+j][idx/64]>>(idx%64))&1)<<j;
   if(type==0||(!types.empty()&&types[0]==type))continue;
   types.push_back(type);
   vector<U> v(n);v[idx/64]=1ULL<<(idx%64);
   for(int j=r-1;j>=0;j--){
    U z=0;
    for(int i=piv[j]/64;i<n;i++)z^=v[i]&x[j][i];
    if(__builtin_parityll(z))v[piv[j]/64]^=1ULL<<(piv[j]%64);
   }
   duals.push_back(v);
 }
 assert(k==1||k==2);
 if(duals.size()!=k){cerr<<"rank deficit"<<endl; return 1;}
 for(int p=0;p<k;p++){
  int mask=1<<p; vector<U> v(n);
  for(int j=0;j<k;j++)if(types[j]==mask)v=duals[j];
  if(k==2&&mask==(types[0]^types[1]))for(int i=0;i<n;i++)v[i]=duals[0][i]^duals[1][i];
  for(int j=0;j<m+k;j++){
    U z=0;for(int i=0;i<n;i++)z^=v[i]&x[j][i];
    assert(__builtin_parityll(z)==(j==m+p));
  }
  for(int i=0;i<n*64;i++)if(v[i/64]>>(i%64)&1)cout<<i<<" ";
  cout<<endl;
 }
}
