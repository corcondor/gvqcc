#include<bits/stdc++.h>
using namespace std; using X=__uint128_t; using W=uint64_t;using U=uint32_t;
const int N=77;
int n,d,n0,nn,nn1;X B76=(X(1)<<76)-1,mask;
U pi_[77],A[18],G[77],H[77],basis[18];
X gx[131072],hx[131072];U idx[131072],prj[131072];bool old[131072];
U R[3];bool shifted[32768];U project(U v){U t=v&((1<<n0)-1);for(int i=n0;i<n;i++)if(v>>i&1)t^=R[i-n0];return t;}
int lo(X x){return W(x)?__builtin_ctzll(W(x)):64+__builtin_ctzll(W(x>>64));}
void show(X x){cout<<W(x)<<" "<<W(x>>64);}
struct Aff{X f,g;};struct B{
 X row[75]={};Aff sp[75]={};int rk=0;
 bool add(X x,Aff a={}){while(x){int j=lo(x);if(!row[j]){row[j]=x;sp[j]=a;rk++;return true;}x^=row[j];a.f^=sp[j].f;a.g^=sp[j].g;}return false;}
 bool solve(X x,Aff &a){while(x){int j=lo(x);if(!row[j])return false;x^=row[j];a.f^=sp[j].f;a.g^=sp[j].g;}return true;}
};
long long tested=0,free_t=0,linear=0,expensive=0,apx=0;int need=1;
bool tryt(int a,int b,int t){
 if(old[t&((1<<n0)-1)] || shifted[project(t)])return false;
 free_t++;
 X rhs=prj[idx[a]]^(X(prj[idx[b]])<<25)^(X(prj[t])<<50);
 X f=0,g=0;
 B mix;
 vector<int>both;
 for(int y=0;y<N;y++){
  X z=X(1)<<y;
  int av=!!(gx[a]&z),bv=!!(gx[b]&z),tv=!!(gx[0]&z);
  int c=!!(hx[a]&z),d1=!!(hx[b]&z);
  auto h=[&](U v){return __builtin_parity(v&t);};
  int req=y<76?h(G[y]):0, req2=(mask&z)?h(H[y]):0;
  int ok[4],cnt=0;
  for(int j=0;j<4;j++){
   int u=j&1,v=j>>1;
   if(((av&v)^(bv&u)^(av&bv))==req&&((c&v)^(d1&u)^(c&d1))==req2)ok[cnt++]=j;
  }
  if(!cnt)return false;
  auto pack=[&](int j){X s=pi_[y];return (j&1?s:0)^(j&2?s<<25:0)^(j==3?s<<50:0);};
  if(cnt==4){both.push_back(y);continue;}
  if(ok[0]&1)f|=z;if(ok[0]&2)g|=z;
  rhs^=pack(ok[0]);
  if(cnt==2)mix.add(pack(ok[0])^pack(ok[1]),{(ok[0]^ok[1])&1?z:0,(ok[0]^ok[1])&2?z:0});
 }
 linear++;
 int nf=both.size();
 // Reject when equations are impossible even if each free site could use all three projected generators.
 B relax=mix;
 for(int y:both)for(int j=0;j<3;j++)relax.add(X(pi_[y])<<(25*j));
 Aff v0{};
 if(!relax.solve(rhs,v0))return false;
 vector<B> bases(nf+1);bases[nf]=mix;
 auto val=[&](int j,int y){X s=pi_[y];return (j&1?s:0)^(j&2?s<<25:0)^(j==3?s<<50:0);};
 for(int i=nf-1;i>=0;--i){bases[i]=bases[i+1];for(int j=1;j<=3;j++)bases[i].add(val(j,both[i]));}
 int depth_budget=500000;
 Aff answer{0,0};
 auto find=[&](auto&& self,int i,X u,Aff ab)->bool{
  if(--depth_budget<0)return false;
  Aff w=ab;if(!bases[i].solve(u,w))return false;
  if(i==nf){answer=w;return true;}
  int y=both[i];X p=X(1)<<y;
  for(int j=0;j<4;j++)if(self(self,i+1,u^val(j,y),{ab.f^(j&1?p:0),ab.g^(j&2?p:0)}))return true;
  return false;
 };
 expensive++;
 if(find(find,0,rhs,{f,g})){
   cout<<idx[a]<<" "<<idx[b]<<" "<<t<<" ";show(answer.f);cout<<" ";show(answer.g);cout<<endl;
   return true;
 }
 if(depth_budget<0)apx++;
 return false;
}
bool check(int a,int b){
 tested++;
 X Z=B76&~(gx[a]|gx[b]),C=mask&~(hx[a]|hx[b]),D=mask&~((hx[a]^gx[a])|(hx[b]^gx[b]));
 // derive homogeneous equations and reject if all output coefficient vectors belong to the old span
 int R[18]={},rk=0;
 auto add=[&](int x){while(x){int j=__builtin_ctz(x);if(!R[j]){R[j]=x;rk++;return;}x^=R[j];}};
 for(X w=Z;w;w&=w-1)add(G[lo(w)]);
 for(X w=C;w;w&=w-1)add(H[lo(w)]);
 if(rk>=n+2)return false;
 for(X w=D;w;w&=w-1){int y=lo(w);add(G[y]^H[y]);if(rk>=n+2)return false;}
 int K[18],m=0;bool ok=false;
 for(int i=0;i<n+2;i++)if(!R[i]){
  int x=1<<i;for(int j=i-1;j>=0;j--)if(__builtin_parity(R[j]&x))x^=1<<j;
  ok|=!old[x&((1<<n0)-1)];K[m++]=x;
 }
 if(!ok)return false;
 int t=0;for(int j=1;j<(1<<m);j++){t^=K[__builtin_ctz(j)];if(tryt(a,b,t))return true;}
 return false;
}
int main(int argc,char**argv){
 W l,h;cin>>n0>>n>>d>>l>>h;mask=X(l)^(X(h)<<64);for(int i=0;i<d;i++)cin>>basis[i];
 for(int i=0;i<n-n0;i++)cin>>R[i];for(auto &x:pi_)cin>>x;for(int i=0;i<n;i++)cin>>A[i];for(auto&x:G){cin>>x;x|=1<<n;}for(auto&x:H){cin>>x;x|=2<<n;}
 basis[d]=1<<n;basis[d+1]=2<<n;
 nn=1<<(d+2);for(int i=0;i<nn;i++){
  U v=0;for(int j=0;j<d+2;j++)if(i>>j&1)v^=basis[j];old[v&((1<<n0)-1)]=true;shifted[project(v)]=true;idx[i]=v;
  for(int j=0;j<76;j++){if(__builtin_parity(v&G[j]))gx[i]|=X(1)<<j;if((mask>>j&1)&&__builtin_parity(v&H[j]))hx[i]|=X(1)<<j;}
   
 }
 for(int t=0;t<1<<(n+2);t++)for(int i=0;i<n;i++)if(t>>i&1)prj[t]^=A[i];
 for(int a=1;a<nn;a++)for(int b=1;b<a;b++)if((a^b)>a && ((a|b)&((1<<d)-1))){
   if(check(a,b))goto done;
 }
 done:
 cerr<<"pairs="<<tested<<" feasible_t="<<free_t<<" derivative_solved="<<linear<<" relaxed="<<expensive<<" large_skip="<<apx<<" sec="<<double(clock())/CLOCKS_PER_SEC<<endl;
}
