#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
struct Z{
 U x[3]{};
 bool operator==(const Z& b)const{return !memcmp(x,b.x,24);}
 Z operator^(Z b)const{for(int i=0;i<3;i++)b.x[i]^=x[i];return b;}
 Z operator&(Z b)const{for(int i=0;i<3;i++)b.x[i]&=x[i];return b;}
 int bit()const{for(int i=0;i<3;i++)if(x[i])return 64*i+__builtin_ctzll(x[i]);return -1;}
};
using L=vector<Z>;
struct H{ size_t operator()(const Z&z)const{return z.x[0]*0x1234567890192385ULL+z.x[1]*0xa601943823417391ULL+z.x[2]*0x3815667639179281ULL;}};
struct B{
 Z a[192];U mask[3]{};int n=0;
 Z red(Z v)const{
  for(int i=0;i<3;i++)for(U m=mask[i]&v.x[i];m;m=mask[i]&v.x[i]){
   int b=__builtin_ctzll(m);
   Z const&d=a[64*i+b];
   v=v^d;
   
  }
  return v;
 }
 bool add(Z v){v=red(v);int b=v.bit();if(b<0)return false;a[b]=v;mask[b/64]|=1ULL<<(b%64);n++;return true;}
};
L span(L const& A){
 L v{Z{}};v.reserve(1UL<<A.size());
 for(Z a:A){int n=v.size();for(int j=0;j<n;j++)v.push_back(v[j]^a);}
 return v;
}
B T;
using P=pair<Z,Z>;
Z code(Z v){return T.red(v);}
void close(L A,L hs){
 B F;for(auto z:A) F.add(z);
 if(T.n==F.n){cerr<<"success "<<hs.size()<<endl;exit(2);}
 auto U=span(A);int n=U.size();
 if(n>=4096){
  vector<Z> hits(hs.size());
  size_t remain=hs.size();
  for(int i=2;i<n&&remain;i+=2){
   B K=T;
   for(auto&x:A)K.add(U[i]&x);
   B Q=F;
   for(auto&x:A)Q.add(U[i]&x);
   if(Q.n-F.n>K.n-T.n){
    for(int d=2;d<n;d+=2){
     Z w=U[i]&U[d];if(code(w).bit()<0&&F.red(w).bit()>=0){A.push_back(w);return close(A,hs);}
    }
    abort();
   }
   // Eliminate products (d*h), (d*h+h), h against d*U+T, then recover witness via d*U+F.
   for(int l=0;l<(int)hs.size();l++){
    if(hits[l].bit()>=0)continue;
    Z v=U[i]&hs[l];
    Z p=K.red(hs[l]),q=K.red(v);
    Z w;
    if(p.bit()<0&&Q.red(hs[l]).bit()>=0)w=hs[l];
    else if(q.bit()<0&&Q.red(v).bit()>=0)w=v;
    else if(q==p&&Q.red(v^hs[l]).bit()>=0)w=v^hs[l];
    else continue;
    for(int d=0;d<n;d+=2){
     Z z=w^(U[i]&U[d]);if(code(z).bit()<0){hits[l]=F.red(z);assert(hits[l].bit()>=0);break;}
    }
    assert(hits[l].bit()>=0);
    remain--;
   }
  }
  map<array<uint64_t,3>,L> next;
  for(int l=0;l<(int)hs.size();l++){
   Z q=hits[l];if(q.bit()>=0)next[{q.x[0],q.x[1],q.x[2]}].push_back(hs[l]);
  }
  cerr<<"stop "<<A.size()<<" "<<remain<<" successors "<<next.size()<<endl;
  for(auto&[z,x]:next){
   L V=A;V.push_back(Z{z[0],z[1],z[2]});close(V,x);
  }
  return;
 }
 unordered_map<Z,L,H> sig;
 vector<unordered_map<Z,Z,H>> cols(n);
 for(int i=2;i<n;i+=2){
   auto& col=cols[i];
   for(int j=2;j<n;j+=2){
    Z cd=U[i]&U[j],r=code(cd);
    col.emplace(r,cd);
    if(i>=j)continue;
    auto&row=sig[r];
    if(row.empty()||F.red(row.front()^cd).bit()>=0)row.push_back(cd);
    if(r.bit()<0&&F.red(cd).bit()>=0){
     cerr<<"advance "<<A.size()<<" "<<hs.size()<<endl;
     A.push_back(cd);return close(A,hs);
    }
   }
 }
 if(hs.empty()){
  unordered_set<Z,H> S;
  for(auto&[r,w]:sig)if(r.bit()>=0)for(auto h:w)S.insert(F.red(h));
  hs.assign(S.begin(),S.end());
 }
 cerr<<"level "<<A.size()<<" "<<hs.size()<<" affine "<<n<<endl;
 map<array<uint64_t,3>,L> next;
 size_t stopped=0;
 vector<int> masks[3][64],all;
   for(int i=2;i<n;i+=2){
    all.push_back(i);
    for(int j=0;j<3;j++){
      int row=0;for(int k=0;k<6;k++)row|=((U[i].x[j]^(U[i].x[j]>>(1<<k)))&1)<<k;
      masks[j][row].push_back(i);
    }
   }
   for(Z h:hs){
   Z r=code(h);Z q;
   auto it=sig.find(r);
   if(it!=sig.end())for(Z w:it->second){q=F.red(w^h);if(q.bit()>=0)break;}
   vector<int> filtered;
   for(int j=0;j<3&&filtered.empty();j++){
    uint64_t v=h.x[j];int a=0,b=0;
    for(int k=0;k<6;k++){
      uint64_t w=v^(v>>(1<<k));
      int row=0;for(int l=0;l<6;l++)if(k!=l)row|=((w^(w>>(1<<l)))&1)<<l;
      if(row){if(!a)a=row;else if(row!=a){b=row;break;}}
    }
    if(a){assert(b);for(int k:{0,a,b,a^b})filtered.insert(filtered.end(),masks[j][k].begin(),masks[j][k].end());}
   }
   if(q.bit()<0)for(int i:(filtered.empty()?all:filtered)){
    auto&col=cols[i];
    Z e=h&U[i];Z rr=code(e);
    for(int j=0;j<2;j++){
     auto t=col.find(j?rr^r:rr);
     if(t!=col.end()){
      q=F.red(e^t->second^(j?h:Z{}));
      if(q.bit()>=0)break;
     }
    }
    if(q.bit()>=0)break;
   }
   if(q.bit()<0){stopped++;continue;}
   next[{q.x[0],q.x[1],q.x[2]}].push_back(h);
 }
 cerr<<"stop "<<A.size()<<" "<<stopped<<" successors "<<next.size()<<endl;
 for(auto&[z,x]:next){
  L V=A; V.push_back(Z{z[0],z[1],z[2]});
  close(V,x);
 }
}
int main(){L A;int n;cin>>n;for(int i=0;i<n;i++){Z z;for(auto&b:z.x)cin>>b;A.push_back(z);T.add(z);}
 cin>>n;for(int i=0;i<n;i++){Z z;for(auto&b:z.x)cin>>b;T.add(z);}
 cerr<<"input rank "<<A.size()<<" target "<<T.n<<endl;
 close(A,{});cerr<<"none"<<endl;}
