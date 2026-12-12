#include<bits/stdc++.h>
using namespace std;
using U=uint64_t;
struct B{
 U p[64]={};
 void add(U x){while(x){int k=__builtin_ctzll(x);if(!p[k]){p[k]=x;return;}x^=p[k];}}
 bool has(U x)const{while(x){int k=__builtin_ctzll(x);if(!p[k])return false;x^=p[k];}return true;}
 U red(U x)const{U y=0;while(x){int k=__builtin_ctzll(x);if(p[k])x^=p[k];else y^=x&-x,x&=x-1;}return y;}
};
U X[10];B Q;
vector<pair<int,int>> planes[9];
long long candidates=0,quads=0,cubics=0;
void init(){
 for(int j=0;j<6;j++)for(int i=0;i<64;i++)X[j]|=U(i>>j&1)<<i;
 Q.add(-1);for(int i=0;i<6;i++)for(int j=0;j<=i;j++)Q.add(X[i]&X[j]);
 for(int k=6;k<=8;k++)for(int a=1;a<1<<(k-1);a++)for(int b=2<<(31-__builtin_clz(a));b<1<<k;b++)if(!(b&(1<<(31-__builtin_clz(a)))))planes[k].emplace_back(a,b);
}
void addq(B&r,U v,int l){r.add(v);for(int i=0;i<l;i++)r.add(v&X[i]);}
bool solve(U a,U b,U c){
 bool low=Q.has(a); X[6]=a;B qa=Q;addq(qa,a,6);B qab=qa;addq(qab,b,7);
 if(!low&&!qab.has(c))return false;
 U v[256]={};for(int i=1;i<128;i++)v[i]=v[i&(i-1)]^X[__builtin_ctz(i)];
 U r=qab.red(c);
 for(auto [i,j]:planes[low?7:6]){
   U m=v[i]&v[j];X[7]=m;
   if(!low){
      B qm=Q;addq(qm,m,6);if(!qm.has(a))continue;
   }else if(r){
      B test=qab;addq(test,m,7);test.add(m&b);if(!test.has(r))continue;
   }
   candidates++;
   B qam=qa;addq(qam,m,7);U w=qam.red(b);
   if(!w){cout<<i<<" "<<j<<" 0 0 ";return true;}
   quads++;
   B R=qam;for(int x=0;x<8;x++)for(int y=0;y<x;y++)for(int z=0;z<y;z++)R.add(X[x]&X[y]&X[z]);
   if(!R.has(w))continue;
   cubics++;
   for(int k=0;k<128;k++)v[k+128]=v[k]^m;
   for(auto [s,t]:planes[8]){
     U n=v[s]&v[t];B T=qam;addq(T,n,8);
     if(T.has(w)){cout<<i<<" "<<j<<" "<<s<<" "<<t<<" ";return true;}
   }
 }
 return false;
}
int main(){
 init();string l;int n=0,h=0;
 while(getline(cin,l)){U a,b,c;istringstream in(l);if(!(in>>a>>b>>c))continue;n++;
 if(solve(a,b,c)){h++;cout<<l<<endl;}
 }cerr<<"hits "<<h<<" of "<<n<<" candidate "<<candidates<<" q "<<quads<<" c "<<cubics<<endl;
}
