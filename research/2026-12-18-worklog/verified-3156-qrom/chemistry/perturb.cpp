#include<bits/stdc++.h>
using namespace std;
using X=__uint128_t;using L=uint64_t;
inline int wt(X x){return __builtin_popcountll(L(x))+__builtin_popcountll(L(x>>64));}
inline int low(X x){return L(x)?__builtin_ctzll(L(x)):64+__builtin_ctzll(L(x>>64));}
X one(int i){return X(1)<<i;}
X getx(){L a,b;cin>>a>>b;return X(a)^(X(b)<<64);}
void put(X x){cout<<L(x)<<" "<<L(x>>64)<<" ";}
X eval(X*M,X x){X r=0;for(;x;x&=x-1)r^=M[low(x)];return r;}
int n,m,d,nlab,goal;
X U[128],V[76],C[5],B[240],T[240],D[128],H[128],L0[128],Y[76],P[2],W[128],g1[3][128],prefer;
int yy[128],zz[128],oo[128],base;
X jac[128],single;vector<X>multi;
set<X>used;
long long tries=0,conds=0,sol=0,states=0;int peak=0;
void test(X g,X A,X G[3],X val){
 tries++;
 X v=prefer & ~val;
 int upper=wt((v|val)&single)+multi.size();
 if(upper<goal)return;
 conds++;
 X RR[128]={},R=one(d);
 for(int l=0;l<3;l++){
  for(X t=G[l];t;t&=t-1){
   int p=low(t),i=(l==0?0:l==1?77:153)+p;
   X a=T[i] ^ (l==1&&(A>>p&1)?R:0);
   while(a){
    int j=low(a);if(j==d)return;
    if(!RR[j]){RR[j]=a;break;}
    a^=RR[j];
   }
  }
 }
 sol++;
 X f=0;
 for(int i=0;i<d;i++)W[i]=0;
 for(int i=d-1;i>=0;i--){
  if(!RR[i])W[i]=one(i);
  else{X w=RR[i]^one(i);if(w&R)f|=one(i);for(w&=R-1;w;w&=w-1){int j=low(w);W[i]^=W[j];if(f>>j&1)f^=one(i);}}
 }
 X r=prefer^(eval(L0,f)&val);
 X F[128]={},Gv[128]={};
 for(int i=0;i<d;i++)for(X t=W[i];t;t&=t-1){int j=low(t);F[j]^=L0[i]&val;Gv[j]|=one(i);}
 X piv[128]={},states0[128],st[128];int nf=0;
 for(int i=0;i<d;i++)if(F[i]){
  X w=F[i];while(w){int j=low(w);if(!piv[j]){piv[j]=w;st[nf]=F[i];states0[nf++]=Gv[i];break;}w^=piv[j];}
 }
 if(nf>28)return;
 int mx=goal-1;X h=0,tgt=0;
 for(unsigned i=0;i<1u<<nf;i++){
  if(i){r^=st[__builtin_ctz(i)];f^=states0[__builtin_ctz(i)];}
  int sc=wt(r&single);if(sc+multi.size()<=mx)continue;
  for(X a:multi)sc+=!!(r&a);
  if(sc>mx){mx=sc;h=f;tgt=r;}
 }
 states+=1u<<nf;
 if(mx>=goal&&used.insert(tgt).second){
  peak=max(peak,mx);
  cout<<mx<<" ";put(g);put(eval(U,h));put(A);
  for(X t=tgt;t;t&=t-1){int p=low(t);cout<<yy[p]<<" "<<zz[p]<<" ";}cout<<endl;
  if(used.size()>=2500)exit(0);
 }
}
void scan(X g,X A){
 X G[3]={},val=0;
 for(int i=0;i<3;i++)G[i]=eval(g1[i],g);
 val=eval(H,g);
 if(wt(G[0])>38){G[0]^=one(77)-1;g^=C[0];}
 for(int z=0;z<8;z++){
  if(z){int l=__builtin_ctz(z);int s=l==0?1:l+2;g^=C[s];G[2]^=eval(g1[2],C[s]);}
  if(wt(G[2])+wt(G[0])+wt(G[1])>77)continue;
  test(g,A,G,val);
  test(g^C[2],A,G,val^(one(m)-1));
 }
}
int main(int argc,char**argv){
 goal=atoi(argv[1]);int depth=atoi(argv[2]);
 cin>>n>>m>>d;
 for(int i=0;i<d;i++)U[i]=getx();
 for(auto &v:V)v=getx();for(auto &v:C)v=getx();
 X w=getx();P[0]=w;P[1]=w^getx();
 for(int i=0;i<229;i++){
  B[i]=getx();
  for(int j=0;j<d;j++)if(wt(B[i]&U[j])%2)T[i]|=one(j);
  int t=(i<77?0:i<153?1:2);int h=i-(t==0?0:t==1?77:153);
  for(X z=B[i];z;z&=z-1)g1[t][low(z)]|=one(h);
 }
 for(int i=0;i<m;i++){
  cin>>yy[i]>>zz[i]>>oo[i];D[i]=getx();
  for(int j=0;j<d;j++)if(wt(D[i]&U[j])%2)L0[j]|=one(i);
  for(X q=D[i];q;q&=q-1)H[low(q)]|=one(i);
  if(!oo[i])prefer|=one(i);
  Y[yy[i]]|=one(i);
 }
 for(auto y:Y)if(wt(y)==1)single|=y;else if(y)multi.push_back(y);
 for(auto a:P){
  X g=eval(V,a);
  scan(g,a);
  auto dfs=[&](auto&&self,X h,X w,int b)->void{
   if(!b)return;
   for(X v=w;v;v&=v-1){X gg=h^V[low(v)];scan(gg,a);self(self,gg,v&(v-1),b-1);}
  };
  dfs(dfs,g,(one(76)-1)^a,depth);
 }
 cerr<<"tries="<<tries<<" eligible="<<conds<<" sol="<<sol<<" states="<<states<<" found="<<used.size()<<" peak="<<peak<<" sec="<<double(clock())/CLOCKS_PER_SEC<<endl;
}
