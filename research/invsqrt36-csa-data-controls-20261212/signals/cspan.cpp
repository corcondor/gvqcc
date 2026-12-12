// Test any conditioned linear updates of one C lane, with <=2 hidden directions.
#include <bits/stdc++.h>
using namespace std;
using u=uint64_t;
int top(u x){return 63-__builtin_clzll(x);}
struct Space{
 u a[44]={},v[16]={};int n=0;
 bool add(u x){while(x){int i=top(x);if(!a[i]){a[i]=v[n++]=x;return true;}x^=a[i];}return false;}
 u reduce(u x)const{for(int i=43;i>=0;i--)if((x>>i)&1)x^=a[i];return x;}
 bool has(u x)const{while(x){u y=a[top(x)];if(!y)return false;x^=y;}return true;}
};
vector<u> H;long long nodes[3][12];int goal;
int progress(Space& F,const Space& L){
 // Reduce hF modulo L while keeping the lift of each pivot. Any dependence
 // gives a new conditionally generated vector in L if the lift is outside F.
 for(u h:H){
  u p[44]={},w[44];
  for(int i=0;i<F.n;i++){
   u z=h&F.v[i],x=z;
   while(x){
    int j=top(x);
    if(L.a[j])x^=L.a[j];
    else if(p[j]){x^=p[j];z^=w[j];}
    else {p[j]=x;w[j]=z;break;}
   }
   if(!x&&F.add(z))return 1;
  }
 }
 return 0;
}
bool walk(Space F,Space L,int d){
 while(F.n<L.n&&progress(F,L)){}
 nodes[d][F.n]++;
 if(F.n==L.n)return true;
 if(d==2)return false;
 vector<u> A={0},R;
 for(int i=0;i<F.n;i++){int n=A.size();for(int j=0;j<n;j++)A.push_back(A[j]^F.v[i]);}
 for(u h:H)for(u v:A)if(!L.has(h&v))R.push_back(F.reduce(h&v));
 sort(R.begin(),R.end());R.erase(unique(R.begin(),R.end()),R.end());
 for(u z:R){Space B=F,Q=L;B.add(z);Q.add(z);if(walk(B,Q,d+1))return true;}
 return false;
}
int main(){
 int n,m,s;u v;
 while(cin>>n>>m>>s){
  memset(nodes,0,sizeof nodes);Space X,T;
  for(int i=0;i<n;i++){cin>>v;X.add(v);}
  for(int i=0;i<m;i++){cin>>v;T.add(v);}
  H.resize(s);for(u& h:H)cin>>h;
  assert(X.n==4&&T.n==8&&s==127);
  bool ok=walk(X,T,0);
  for(int j=0;j<3;j++)for(int p=4;p<=10;p++)if(nodes[j][p])cout<<"extra "<<j<<" final span "<<p<<" nodes "<<nodes[j][p]<<endl;
  cout<<"at most 6 products feasible: "<<ok<<endl;
 }
}
