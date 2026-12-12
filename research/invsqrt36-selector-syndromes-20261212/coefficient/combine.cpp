#include<bits/stdc++.h>
using namespace std;
int ok[128][4096],a[128],b[128],fix[128],ct[128],rk[128][128];
int repr(int u,int v){if(!u||!v||u==v)return 0;int z=u^v;int i=min({u,v,z}),j=max({u,v,z})^i;return i*64+j;}
int bit(int i){return __builtin_ctz(i);}
int project(int x,int u){
 int k=bit(u);if(x>>k&1)x^=u;return (x&((1<<k)-1))+(x>>(k+1)<<k);
}
int ch(int u,int v,int w){return ok[u][repr(project(v,u),project(w,u))];}
int line(int u,int v,int c,int d){
 for(int x:{u,v,u^v}){
  int h=(x==u?(fix[x]?v:0): x==v?(fix[x]?u:0): (fix[x]?0:u));
  int y=c^(c>>7?(128^h):0),z=d^(d>>7?(128^h):0);
  if(!ch(x,y,z))return 0;
 }
 return 1;
}
int main(){
 for(auto&row:ok)for(int &x:row)x=1;
 int x,k,i,j,l;string r;
 while(cin>>x>>k>>i>>j>>l>>r){
  int h=x%128;fix[h]=x>>7;ct[h]++;
  ok[h][0]=(i==0);
  int n=0; 
  n=0;for(int a=1;a<64;a++)for(int b=a+1;b<64;b++)if((a^b)>b)ok[h][repr(a,b)]=(r[n++]!='0');
  assert(n==651);
 }
 cout<<"cuts "<<count(ct,ct+128,1)<<endl;
 int n=0,pure=0,chain=0,n0=0;
 for(int u=1;u<128;u++)for(int v=u+1;v<128;v++)if(v<(u^v)){
  int n1=0;
  for(int c=1;c<128;c++)for(int d=c+1;d<256;d++)if(d<(c^d)){
    if(!line(u,v,c,d))continue; n0++;
    if(d<128){
     if(!line(c,d,u,v))continue;
     pure++;}
    else {if(!ch(c,u,v))continue;chain++;}
    if(ct[u]&&ct[v]&&ct[u^v]&&ct[c]&&(d>=128||(ct[d]&&ct[c^d])))cout<<"full "<<u<<" "<<v<<" "<<c<<" "<<d<<endl;
    n1++;
  }
  if(n1)n++;
 }
 cout<<"partial "<<n0<<" pure "<<pure<<" chain "<<chain<<" P "<<n<<endl;
}
