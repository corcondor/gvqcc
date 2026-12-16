#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
struct V{
 U z[3]={};
 V& operator^=(const V& b){for(int i=0;i<3;i++)z[i]^=b.z[i];return *this;}
 int h()const{
  for(int i=2;i>=0;i--)if(z[i])return i*64+63-__builtin_clzll(z[i]);
  return -1;
 }
 void read(){cin>>z[0]>>z[1]>>z[2];}
};
struct B{
 V a[192];int n=0;
 bool add(V x){
  int h;
  while((h=x.h())>=0){
   if(!a[h].z[h/64]){a[h]=x;n++;return true;}
   x^=a[h];
  }return false;
 }
};
struct Pair{U a,b;V p,q;};
struct E{int d;Pair p[12];};
E g[160];int d,n,nt;V T[144];
int survive(U v,U w=0,bool testT=false){
 B B0;
 for(int i=0;i<n;i++){
  E&e=g[i];V a[4],b[4];int occ=0;
  for(int j=0;j<e.d;j++){
   auto& y=e.p[j];V x=y.p,z=y.q;
   int m=__builtin_parityll(y.a&v)|(__builtin_parityll(y.b&v)<<1);
   if(w)m|=(__builtin_parityll(y.a&w)<<2)|(__builtin_parityll(y.b&w)<<3);
   while(m){
    int k=__builtin_ctz(m);
    if(!(occ&(1<<k))){
     occ|=1<<k; a[k]=x;b[k]=z;
     // store pivots compactly in upper bits
     a[k].z[2]|=U(m&3)<<62;b[k].z[2]|=U(m>>2)<<62;
     break;
    }
    m^=(a[k].z[2]>>62)|((b[k].z[2]>>62)<<2);x^=a[k];z^=b[k];
    x.z[2]&=(1ULL<<62)-1;z.z[2]&=(1ULL<<62)-1;
   }
   if(!m){B0.add(x);B0.add(z);}
  }
 }
 if(testT)for(int i=0;i<nt;i++)if(B0.add(T[i]))return -1;
 return B0.n;
}
// linear indicators for dimension loss under a single hyperplane
// group of d pairs loses 0,1 or 2 according as the d-vectors r and s are both 0, dependent, independent
struct ind{U r[3];};
ind inds[40][1024];int tot;
ind operator^(ind a,ind b){for(int z=0;z<3;z++)a.r[z]^=b.r[z];return a;}
U rngstate=81257321;
U rng(){rngstate^=rngstate<<7;rngstate^=rngstate>>9;return rngstate;}
int main(int argc,char**argv){
 cin>>d>>n>>nt;
 int sum=0;
 for(int i=0;i<n;i++){
  auto&e=g[i];cin>>e.d;
  for(int j=0;j<e.d;j++){
   auto& p=e.p[j];cin>>p.a>>p.b;p.p.read();p.q.read();sum++;
  }
 }
 for(int i=0;i<nt;i++)T[i].read();
 cout<<"dimension "<<d<<" plen "<<n<<" slots "<<sum<<" T "<<nt<<" rank "<<survive(0,0,true)<<endl;
 if(d<=30){
  // lookup tables over groups of 64 equations
  int nword=(sum+63)/64;int res[10][64]={};
  int k=0;
  for(int i=0;i<n;i++){
   auto&e=g[i];if(k%64+e.d>64)k=(k+63)&~63;
   for(int j=0;j<e.d;j++,k++){
    U a=e.p[j].a,b=e.p[j].b;int c=k/64;res[c][k%64]=j?0:e.d;
    for(int t=0;t<d;t++){
     if(a>>t&1)inds[c*4+t/8][1<<(t%8)].r[0]|=1ULL<<(k%64);
     if(b>>t&1)inds[c*4+t/8][1<<(t%8)].r[1]|=1ULL<<(k%64);
    }
   }
  }
  nword=(k+63)/64;
  for(int i=0;i<nword*4;i++)for(int j=1;j<256;j++)if(j&(j-1))inds[i][j]=inds[i][j&(j-1)]^inds[i][j&-j];
  // all-zero groups counted with 3=0 losses; two nonzero distinct rows have no zero among r,s,r+s
  U begin[10]={},one[10]={},end[10]={},all[10]={};
  for(int w=0;w<nword;w++)for(int i=0;i<64;i++)if(int h=res[w][i]){
   begin[w]|=1ULL<<i;end[w]|=1ULL<<(i+h-1);all[w]|=((1ULL<<h)-1)<<i;
  }
  vector<U> pass;
  U s1=0,s2=0,coarse=0,exact=0,allT=0;int best=0,rbest=0;vector<U> ar;U bv=0;
  B W2;
  int singles=0;
  for(int i=0;i<n;i++)if(g[i].d>1){for(int j=0;j<g[i].d;j++){W2.add(g[i].p[j].p);W2.add(g[i].p[j].q);}}else singles++;
  int mins=(190-W2.n+1)/2;
  B proj=W2;for(int i=0;i<nt;i++)proj.add(T[i]);assert(proj.n==190&&singles<64);
  U sg=(1ULL<<singles)-1;
  for(U v=1;v<(1ULL<<d);v++){
   int left=sum;
   U su=0;
   for(int i=0;i<nword;i++){
    ind h={};for(int u=0;u<(d+7)/8;u++)h=h^inds[i*4+u][(v>>(8*u))&255];
    // test whether each field has a nonzero lower part or the high bit set
    auto has=[&](U a)->U{return (a|((a|end[i])-begin[i]))&end[i];};
    U x=has(h.r[0]),y=has(h.r[1]),z=has(h.r[0]^h.r[1]);
    if(!i)su=sg&~(x|y);
    left-=__builtin_popcountll(x|y)+__builtin_popcountll(x&y&z);
   }
   best=max(best,left);
   s1+=left>=94;
   if(left<72||__builtin_popcountll(su)<mins)continue;
   coarse++;
   B cur=W2;
   for(U u=su;u;u&=u-1){auto&p=g[__builtin_ctzll(u)].p[0];cur.add(p.p);cur.add(p.q);}
   if(cur.n<190)continue;
   exact++;
   int r=survive(v);
   if(r>rbest){rbest=r;bv=v;}
   if(r>=143&&survive(v,0,true)>=0)allT++;
   if(r>=188){s2++;if(survive(v,0,true)!=-1)pass.push_back(v);}
  }
  cout<<"enum "<<((1ULL<<d)-1)<<" upper94 "<<s1<<" best_slots "<<best<<" rank188 "<<s2<<" quotient_dim "<<190-W2.n<<" coarse "<<coarse<<" quotient_ok "<<exact<<" rbest "<<rbest<<" arg "<<bv<<" Tpass "<<pass.size()<<" allT "<<allT<<endl;
 }else{
  // rank of nonzero planes reached by moving along two annullers orthogonal to random groups
  int m=argc>1?atoi(argv[1]):10000;
  int mx=0,r1=0,ok=0;
  for(int r=0;r<m;r++){
   U Q[64];for(int j=0;j<d;j++)Q[j]=U(1)<<j;int h=d;
   while(h>3){
    E&e=g[rng()%n];auto&t=e.p[rng()%e.d];
    for(U a:{t.a,t.b}){
     int j=0;while(j<h&&!__builtin_parityll(Q[j]&a))j++;
     if(j==h)continue;U x=Q[j];Q[j]=Q[--h];
     for(j=0;j<h;j++)if(__builtin_parityll(Q[j]&a))Q[j]^=x;
    }
   }
   int a=survive(Q[0]),b=survive(Q[0],Q[1]);
   mx=max(mx,b);r1=max(r1,a);
   if(b>=188&&survive(Q[0],Q[1],true)>=0){ok++;cout<<"pass "<<Q[0]<<" "<<Q[1]<<endl;}
  }
  cout<<"samples "<<m<<" max single "<<r1<<" max double "<<mx<<" Tpass "<<ok<<endl;
 }
}
