#include <bits/stdc++.h>
using namespace std;using U=uint64_t;using X=__uint128_t;
struct Term { U a,b,c; };
int xrank(vector<X> a){int r=0;for(int j=127;j>=0&&r<(int)a.size();--j){int i=r;while(i<(int)a.size()&&!(a[i]>>j&1))i++;if(i==(int)a.size())continue;swap(a[i],a[r]);for(i=r+1;i<(int)a.size();++i)if(a[i]>>j&1)a[i]^=a[r];r++;}return r;}
int brank(vector<U> a){int r=0;for(int j=63;j>=0&&r<(int)a.size();--j){int i=r;while(i<(int)a.size()&&!(a[i]>>j&1))i++;if(i==(int)a.size())continue;swap(a[i],a[r]);for(i=r+1;i<(int)a.size();++i)if(a[i]>>j&1)a[i]^=a[r];r++;}return r;}
int main(int argc,char**argv){for(int idx=0;idx<27;idx++){
 if(argc>1&&idx!=atoi(argv[1]))continue;
 ifstream in("forms"+to_string(idx)+".txt");int n,m,k;in>>n>>m>>k;vector<Term> ts(k);for(auto&t:ts){in>>t.a>>t.b>>t.c;t.c<<=n;}
 long long total=0,small=0,lower=0,rank9=0,pass=0;map<int,int> cnt,failhist;vector<array<int,4>> wins;
 for(int a=0;a<k;a++)for(int b=a+1;b<k;b++)for(int c=b+1;c<k;c++)for(int d=c+1;d<k;d++){
 ++total;vector<Term> t{ts[a],ts[b],ts[c],ts[d]}; // basis of covectors
 array<U,64> v{},w{};int D=0;
 auto encode=[&](U x){U y=0;while(x){int j=63-__builtin_clzll(x);if(!v[j]){v[j]=x;w[j]=1ull<<D++;y^=w[j];break;}x^=v[j];y^=w[j];}return y;};
 for(auto &z:t){z.a=encode(z.a);z.b=encode(z.b);z.c=encode(z.c);}assert(D<=12);
 // Exterior cubic coefficients, contractions in the pair basis.
 int pairid[12][12]={},n2=0;for(int i=0;i<D;i++)for(int j=i+1;j<D;j++)pairid[i][j]=pairid[j][i]=n2++;
 vector<X> rows(D);for(int i=0;i<D;i++)for(int j=i+1;j<D;j++)for(int l=j+1;l<D;l++){bool parity=0;for(auto z:t){auto bit=[](U x,int r){return bool(x>>r&1);};parity^=(bit(z.a,i)&bit(z.b,j)&bit(z.c,l))^(bit(z.a,i)&bit(z.b,l)&bit(z.c,j))^(bit(z.a,j)&bit(z.b,i)&bit(z.c,l))^(bit(z.a,j)&bit(z.b,l)&bit(z.c,i))^(bit(z.a,l)&bit(z.b,i)&bit(z.c,j))^(bit(z.a,l)&bit(z.b,j)&bit(z.c,i));}if(parity){rows[i]^=X(1)<<pairid[j][l];rows[j]^=X(1)<<pairid[i][l];rows[l]^=X(1)<<pairid[i][j];}}
 int r=xrank(rows);cnt[r]++;if(r>9)continue;small++;if(r<9){lower++;continue;}rank9++;
 // A rank9 sum of three decomposable cubic forms must be a direct sum.
 // Thus exactly 21 nonzero dual vectors (mod the contraction kernel)
 // contract to alternating rank 2; their span must be all 9 dimensions.
 // If D>9, each quotient vector has 2^(D-9) preimages.
 X f=0;int hits=0;vector<U> hit;for(U i=1;i<(1ull<<D);i++){f^=rows[__builtin_ctzll(i)];if(!f)continue;U mat[12]={};for(int x=0;x<D;x++)for(int y=x+1;y<D;y++)if(f>>pairid[x][y]&1){mat[x]^=1ull<<y;mat[y]^=1ull<<x;}
 int x=0;while(x<D&&!mat[x])x++;assert(x<D);int y=__builtin_ctzll(mat[x]);U p=mat[x],q=mat[y];bool is=true;for(int z=0;z<D;z++)if(mat[z]!=(((mat[z]>>y&1)?p:0)^((mat[z]>>x&1)?q:0))){is=false;break;}if(is){hits++;hit.push_back(i^(i>>1));}}
 int expect=21<<(D-9);failhist[hits>>(D-9)]++;if(hits==expect&&brank(hit)==D){pass++;wins.push_back({a,b,c,d});}
 }
 cout<<"block="<<idx<<" tested="<<total<<" support<=9="<<small<<" below9="<<lower<<" rank9="<<rank9<<" rank2_distribution_pass="<<pass<<" support_hist=";for(auto [r,v]:cnt)cout<<r<<":"<<v<<",";cout<<" contraction_hist=";for(auto [r,v]:failhist)cout<<r<<":"<<v<<",";cout<<"\n";for(auto z:wins)cout<<"CANDIDATE "<<z[0]<<" "<<z[1]<<" "<<z[2]<<" "<<z[3]<<"\n";cout.flush();
 }}
