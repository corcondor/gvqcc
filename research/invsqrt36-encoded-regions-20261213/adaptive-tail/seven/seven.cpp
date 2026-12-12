#include<bits/stdc++.h>
using namespace std;
constexpr int N=8;
int mat[11][64],p[N],bas[N][N][6],dim[N][N],idx[8];
using S=array<array<int,64>,N>;
// A link records the image, a preimage table, and a kernel basis
// of the difference on the intersection of two legal input domains.
struct Link{ int i,j,slack,rank; uint64_t image;int src[64];int ker[7],k;};
long long counter[8],loops[8],cands[8];int rows[7][3],maxd=7,space_id;
bool go(S&x,int active,int depth){
 counter[depth]++;
 if(!active){
 // Level 0 is the identity on the entire six-bit domain. Every other
 // peeled map must be its restriction at a leaf.
 for(int i=0;i<N;i++)for(int j=0;j<64;j++)assert(x[i][j]==-1||x[i][j]==j);
 
 bool done=false;
 auto valid=[&](int i,int word){for(int j=0;j<64;j++)if(mat[i][j]>=0){
 int u=j;for(int a=6;a>=0;a--)if(word>>rows[a][0]&1 && __builtin_parity(u&rows[a][2]))u^=rows[a][1];
 if(u!=mat[i][j])return false;
 } return true;};
 for(int a=0;a<128;a++)if(valid(8,a)){
  for(int b=0;b<128;b++)if((space_id||b==(a^p[4]^p[5]))&&valid(9,b)&&valid(10,b^p[1]^p[2]))done=true;
 }
 if(!done)return false;
for(auto&a:rows)cout<<a[0]<<" "<<a[1]<<" "<<a[2]<<endl;return true;}
 Link l[28];int nl=0;
 for(int i=0;i<N;i++)for(int j=0;j<i;j++){
  int cnt=__builtin_popcount((p[i]^p[j])&active);int vv[6]={},xx[6]={};
  Link a{};a.i=i;a.j=j;a.k=0;a.rank=0;a.image=1;a.src[0]=0;
  for(int k=0;k<dim[i][j];k++){
   int u=bas[i][j][k],v=x[i][u]^x[j][u];
   while(v){int t=__builtin_ctz(v);if(!vv[t]){vv[t]=v;xx[t]=u;a.rank++;break;}v^=vv[t];u^=xx[t];}
   if(!v)a.ker[a.k++]=u;
  }
  if(a.rank>cnt)return false;
  if(!cnt||a.rank<cnt-1)continue;
  a.slack=cnt-a.rank;
  for(int t=0;t<6;t++)if(vv[t])for(uint64_t z=a.image;z;z&=z-1){int u=__builtin_ctzll(z);a.src[u^vv[t]]=a.src[u]^xx[t];a.image|=1ull<<(u^vv[t]);}
  l[nl++]=a;
 }
 if(depth==maxd)return false;
 loops[depth]++;
 for(int b=active;b;b&=b-1){
  int g=__builtin_ctz(b),m=1<<g;
  // For a saturated pair, the peeled update must decrease rank.
  // Its output direction is in the image. The controlling functional
  // is zero on the kernel and one on a preimage of the direction.
  uint64_t dirs=~1ull;
  int eqs[200],ne=0;
  for(int h=0;h<nl;h++){
   auto&a=l[h];if(!((p[a.i]^p[a.j])&m)||a.slack)continue;
   dirs&=a.image;int level=(p[a.i]&m)?a.i:a.j;
   for(int k=0;k<a.k;k++)eqs[ne++]=x[level][a.ker[k]];
  }
  while(dirs){
   int v=__builtin_ctzll(dirs);dirs&=dirs-1;
   int n=ne;eqs[n++]=v;
   for(int h=0;h<nl;h++){
    auto&a=l[h];if(!((p[a.i]^p[a.j])&m))continue;
    int level=(p[a.i]&m)?a.i:a.j;
    if(!a.slack)eqs[n++]=64|x[level][a.src[v]];
    else if(!(a.image>>v&1))for(int k=0;k<a.k;k++)eqs[n++]=x[level][a.ker[k]];
   }
   // GF(2) elimination. The seventh bit is the affine right-hand side.
   int qr[7]={};
   for(int j=0;j<n;j++){int e=eqs[j];while(e){int t=__builtin_ctz(e);if(!qr[t]){qr[t]=e;break;}e^=qr[t];}if(qr[6])break;}
   if(qr[6])continue;
   int sol[64]={},ns=1;
   for(int j=5;j>=0;j--){
    if(!qr[j]){for(int k=0;k<ns;k++)sol[k+ns]=sol[k]|(1<<j);ns*=2;}
    else for(int k=0;k<ns;k++)sol[k]|=__builtin_parity((sol[k]|64)&qr[j])<<j;
   }
   for(int k=0;k<ns;k++)if(sol[k]){
    int z=sol[k];cands[depth]++;
    S y=x;for(int j=0;j<N;j++)if(p[j]&m)for(int&u:y[j])if(u!=-1&&__builtin_parity(u&z))u^=v;
    rows[depth][0]=g;rows[depth][1]=v;rows[depth][2]=z;
    if(go(y,active^m,depth+1))return true;
   }
  }
 }
 return false;
}
int main(int argc,char**argv){
 for(auto&a:mat)for(int&u:a)cin>>u;
 space_id=atoi(argv[1]);
 S start;
 for(int i=0;i<N;i++){
  copy(mat[i],mat[i]+64,start[i].begin());
  for(int j=0;j<i;j++){
   uint64_t span=1;
   for(int k=1;k<64;k++)if(mat[i][k]>=0&&mat[j][k]>=0&&!(span>>k&1)){
    bas[i][j][dim[i][j]++]=k;
    for(uint64_t z=span;z;z&=z-1)span|=1ull<<(__builtin_ctzll(z)^k);
   }
  }
 }
 int it=0;
 while(cin>>p[0]){
  for(int j=1;j<N;j++)cin>>p[j];it++;
  if(go(start,127,0)){cout<<"FOUND "<<it<<endl;for(int u:p)cout<<u<<" ";cout<<endl;return 0;}
  
 }
 for(auto v:counter)cout<<v<<" ";
 cout<<endl;
}
