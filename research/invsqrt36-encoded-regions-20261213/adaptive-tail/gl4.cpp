// Lower bound for two controlled linear pairs. Original mapping by Syed Asad Ali.

// g++ -O3 -std=c++17 gl4.cpp -o gl4 && ./gl4
//
// A word has 4 blocks of 11 coefficient bits. At level i the input
// coefficients for q0,q22,q3,q32 sit at i,i+11,i+22,i+33. The level-0
// inputs are 1,4,5, with the second and fourth bits identically zero.
// Every higher level affinely spans F2^4. H is the initial data space,
// O the required output space. Each copy requires rows (1462,876)
// and (877,1754), the same as the original three controlled exchanges.
//
// Free linear maps, unlimited retention, and zero erasure cost are
// relaxations. A paid step appends one current linear form gated by an
// arbitrary affine selector from the family under test. The affine
// constant only adds a current row and is removed. A 6-step completion
// has dimension at most 10, of which H+O occupies 8. Only two new rows
// modulo H+O may be appended, denoted e1,e2. Once an available product
// lies in this required subspace, it can be chosen first. Its addition
// cannot obstruct any completion because each successful final space
// already contains it. Omit linearly dependent products later.
//
// The GL(2,2) action mixing the two copies commutes with the target
// blocks and preserves H, including the absent inputs at level 0.
// The first nonzero row therefore has just four orbits, represented by
// 1,2,3 (rank one) and 9 (rank two). No later row is symmetry-restricted.
// This is a lower bound only in the stated selector-linear model.
#include <algorithm>
#include <vector>
#include <unordered_set>
#include <iostream>
#include <cassert>
#include <cstdint>
using namespace std;
using U=uint64_t;
U H[16],O[16],RH[4][2048],RO[4][2048];
struct Selector { U m; U trial[4]; };
vector<Selector> masks;
long long visits[7];
inline U reduceH(U x) {return RH[0][x&2047]^RH[1][(x>>11)&2047]^RH[2][(x>>22)&2047]^RH[3][x>>33];}
inline U reduceO(U x) {return RO[0][x&2047]^RO[1][(x>>11)&2047]^RO[2][(x>>22)&2047]^RO[3][x>>33];}
int trans[4]={1,2,3,9};
bool dfs(int n, int e, U e1, U e2, U* S, U* T) {
 visits[n]++;
 if(n==4+e)return true;
 U ex[4]={0,e1,e2,e1^e2};
 int k=1<<n;
 auto solve=[&](U x,U y,U r,U m, int ee,U a,U b){
   for(int i=0;i<k;i++)if(S[i]==x)return false;
   U sn[64],tn[64];
   for(int i=0;i<k;i++){
      sn[i]=S[i];sn[i+k]=S[i]^x;
      tn[i]=T[i];tn[i+k]=T[i]^r;
   }
   if(dfs(n+1,ee,a,b,sn,tn)){
     cout<<"gate "<<n<<" x="<<x<<" operands "<<y<<" * "<<(m&2047)<<" extra="<<ee<<endl;
     return true;
   }
   return false;
 };
 if(e==2) {
    // Only products in span(H,O,e1,e2) can be used. A first valid
    // product may be added greedily because it consumes a dimension
    // of the prescribed target space, while keeping every earlier row.
    constexpr U HALF=(1ULL<<22)-1;
    for(auto& z:masks){
      for(int i=0;i<k;i++){
        U u=S[i]&z.m, r=reduceO(u);
        for(int j=0;j<4;j++){
           U q=r^ex[j], v=q&HALF;
           if(v!=0 && v!=z.trial[1]&&v!=z.trial[2]&&v!=z.trial[3])continue;
           U w=q>>22;
           if(w!=0 && w!=z.trial[1]&&w!=z.trial[2]&&w!=z.trial[3])continue;
           for(int l=0;l<4;l++)if(z.trial[l]==v)for(int t=0;t<4;t++)if(z.trial[t]==w){
              int h=l+4*t;
              U x=reduceH(u^(H[h]&z.m));
              int p=0;while(p<k && S[p]!=x)p++;if(p<k)continue;
              return solve(x,H[h]^S[i],ex[j],z.m,e,e1,e2);
           }
        }
      }
    }
    return false;
 }
 unordered_set<U> seen;
 for(auto& z:masks)for(int i=0;i<k;i++)for(int l=0;l<(n==0?4:16);l++){
    int h=n==0?trans[l]:l;
    U y=S[i]^H[h],x=reduceH(y&z.m),r=reduceO(x);
    U key=x;for(int j=1;j<k;j++)key=min(key,x^S[j]);
    if(!key||!seen.insert(key).second)continue;
    bool bump=(r!=0&&(e==0||r!=e1));
    if(solve(x,y,r,z.m,e+bump,e==0?r:e1,e==1?r:e2))return true;
    if(!bump)return false; // free rank step within span(H,O,e1)
 }
 return false;
}
U basis[44];
U red(U x){for(int j=43;j>=0;j--)x=min(x,x^basis[j]);return x;}
void add(U x){x=red(x);assert(x);basis[63-__builtin_clzll(x)]=x;}
U repeat(U x){return x*(1ULL+(1ULL<<11)+(1ULL<<22)+(1ULL<<33));}
int main(int argc,char** argv){
 for(int j=0;j<4;j++){
    H[1<<j]=U(2047-(j&1))<<(11*j);
    O[1<<j]=(j&1?877+(1754ULL<<11):1462+(876ULL<<11))<<(22*(j/2));
    add(H[1<<j]);
 }
 for(int i=1;i<16;i++){H[i]=H[i&(i-1)]^H[i&-i];O[i]=O[i&(i-1)]^O[i&-i];}
 for(int j=0;j<4;j++)for(int i=0;i<2048;i++)RH[j][i]=red(U(i)<<(11*j));
 for(int j=0;j<4;j++)add(O[1<<j]);
 for(int j=0;j<4;j++)for(int i=0;i<2048;i++)RO[j][i]=red(U(i)<<(11*j));
 for(int j=0;j<3;j++){
  if(argc>1&&argv[1][0]-'1'!=j)continue;
  masks.clear();fill(visits,visits+7,0);
  vector<int> V={512,273,128,64,j?40:34,j?4:8,j?2:4};
  if(j==2)V={512,273,146,64,56,4};
  for(int i=1;i<(1<<V.size());i++){
    int a=0,m=0;for(unsigned p=0;p<V.size();p++)if(i>>p&1)a^=V[p];
    for(int p=0;p<10;p++)if(a>>p&1)m^=(2<<p)-1;
    Selector z;z.m=repeat(m);
    for(int h=0;h<4;h++)z.trial[h]=reduceO(H[h]&z.m);
    masks.push_back(z);
  }
  U s[64]={},t[64]={};
  cout<<(j==2?"A0":(j?"V2":"V1"))<<" solving"<<endl;
  bool ok=dfs(0,0,0,0,s,t);
  cout<<"solution="<<ok<<" counts ";for(auto v:visits)cout<<v<<" ";cout<<endl;
  if(ok!=(j==2))return 1;
 }
}
