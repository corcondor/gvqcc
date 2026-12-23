// Chemistry short-fiber interpolation: enumerate high products sharing all admissible row masks.
// For each left linear form, enforce full fibers by ordinary elimination, then
// solve one-option rows first and test remaining admissible masks in parallel.
#include <bits/stdc++.h>
using namespace std;
using W=uint64_t;
struct V{
 W a[4]={};
 V operator^(V x)const{V p;for(int i=0;i<4;i++)p.a[i]=a[i]^x.a[i];return p;}
 V operator&(V x)const{V p;for(int i=0;i<4;i++)p.a[i]=a[i]&x.a[i];return p;}
 int pivot()const{for(int i=3;i>=0;i--)if(a[i])return i*64+63-__builtin_clzll(a[i]);return -1;}
 bool bit(int i)const{return a[i/64]>>(i%64)&1;}
 void set(int i){a[i/64]|=1ull<<(i%64);}
 bool dot(V x)const{return __builtin_parityll((a[0]&x.a[0])^(a[1]&x.a[1])^(a[2]&x.a[2])^(a[3]&x.a[3]));}
};
V readv(){V v;for(auto &x:v.a)cin>>hex>>x;return v;}
ostream& operator<<(ostream&o,V v){for(auto x:v.a)o<<hex<<x<<" ";return o;}
struct B{
 V piv[256],rep[256];
 bool add(V x,V&r){
    int p;
    while((p=x.pivot())>=0&&piv[p].bit(p)){x=x^piv[p];r=r^rep[p];}
    if(p<0)return false;
    piv[p]=x;rep[p]=r;return true;
 }
 V rem(V x)const{for(int j=127;j>=0;j--)if(x.bit(j))x=x^piv[j];return x;}
};
struct Mask{
 static constexpr int WDS=12;
 W x[WDS]={};
 void set(int p){x[p/64]|=1ull<<(p%64);}
 Mask operator^(const Mask&v)const{Mask r;for(int i=0;i<WDS;i++)r.x[i]=x[i]^v.x[i];return r;}
};
Mask top,low,all;
int nword;
bool ok(const Mask&m,const Mask&p){
    for(int j=0;j<nword;j++){
        W z=(m.x[j]&p.x[j])|top.x[j];
        if(((z-low.x[j])&top.x[j])!=top.x[j])return false;
    }
    return true;
}
V eval(const vector<V>&u,W a){
 V v;while(a){v=v^u[__builtin_ctzll(a)];a&=a-1;}return v;
}
struct Item{V a,b,z;Mask mask;};
int main(){
 W seed;int n,m,r,N;cin>>n>>m>>r>>N>>seed;
 if(!cin || n<60||n>64 || m<1 || r!=99 || N<1)return 1;
 mt19937_64 rng(seed);
 vector<V> U,T;
 for(int j=0;j<n;j++)U.push_back(readv());
 for(int j=0;j<m;j++)T.push_back(readv());
 V P=readv();V prefix;for(int i=0;i<128;i++)prefix.set(i);
 vector<V> force;vector<pair<int,V>> tests;int at=0;
 for(int i=0;i<r;i++){
    int k,row;cin>>dec>>row>>k;
    if(!cin||k<1||k>=64||row<128||row>=227)return 1;
    if(k+1+at%64>64)at=(at+63)&~63;
    if(at+k+1>64*Mask::WDS)return 1;
    if(k==1){V x=readv();x.set(row);force.push_back(x);continue;}
    low.set(at);
    for(int j=0;j<k;j++){V x=readv();x.set(row);tests.push_back({at,x});all.set(at++);}
    top.set(at++);
 }
 assert(cin&&at<=Mask::WDS*64);nword=(at+63)/64;
 B HB,UB;
 for(auto u:U){V rep;UB.add(u&prefix,rep);}
 for(auto t:T){V rep;HB.add(t&prefix,rep);}
 vector<Item> hits;
 struct Block { W match[768][4]={}; };
 vector<Block*> blocks;
 vector<vector<int>> setrows;int base=0;
 for(int i=0;i<at;i++){
    if(low.x[i/64]>>(i%64)&1)base=i;
    if(top.x[i/64]>>(i%64)&1){
       vector<int> v;
       for(int j=base;j<i;j++)v.push_back(j);
       setrows.push_back(v);
    }
 }
 auto pos=[](const Mask&m,int j){return (m.x[j/64]>>(j%64))&1;};

 for(int epoch=0;epoch<N;epoch++){
    W am=rng()&(~0ULL>>(64-n));V a=eval(U,am);
    if(epoch&1)a=a^P;
    B G=HB;
    vector<V> Z;
    for(auto u:U){
        V z=a&u,rep=z;
        if(!G.add(z&prefix,rep))Z.push_back(rep);
    }
    Z.push_back(a&P);Z.push_back(P);
    for(V x:force){
        int j=0;while(j<int(Z.size())&&!Z[j].dot(x))j++;
        if(j==int(Z.size()))continue;
        V z=Z[j];Z[j]=Z.back();Z.pop_back();
        for(auto&v:Z)if(v.dot(x))v=v^z;
    }
    B ind=UB;
    int nn=0;
    for(V v:Z){
        V t;
        if(ind.add(v&prefix,t))Z[nn++]=v;
        else if(ind.rem(v&prefix).pivot()<0 && UB.rem(v&prefix).pivot()<0){
            bool useful=false;
            for(auto [loc,x]:tests)if(v.dot(x)){useful=true;break;}
            if(useful)Z[nn++]=v;
        }
    }
    Z.resize(nn);
    vector<Mask> Zmask(Z.size());
    for(int i=0;i<int(Z.size());i++)for(auto [at,x]:tests)if(Z[i].dot(x))Zmask[i].set(at);
    Mask acc=all;
    int d=Z.size();assert(d<=28);
    for(int j=1;j<(1<<d);j++){
       acc=acc^Zmask[__builtin_ctz(j)];
       if(!ok(acc,all))continue;
       V z=eval(Z,j^(j>>1));V rem=UB.rem(z&prefix);
       if(rem.pivot()<0)continue;
       // Recover the actual second operand, retaining any necessary P shift.
       B A;
       for(V u:U){V b=u;A.add(a&u,b);}
       V h=P;A.add(a&P,h);
       V b;
       B D=A;
       if(D.add(z,b)){b={};if(A.add(z^P,b))abort();}
       assert((a&b).pivot()>=0);
       vector<vector<int>> opts;
       for(auto&group:setrows){
           vector<int> v;
           for(int j:group)if(pos(acc,j))v.push_back(j);
           if(v.size()<group.size())opts.push_back(v);
       }
       stable_sort(opts.begin(),opts.end(),[](auto&a,auto&b){return a.size()<b.size();});
       for(int bi=0;bi<int(blocks.size());bi++){
        auto data=blocks[bi];
        W found[4]={~0ULL,~0ULL,~0ULL,~0ULL};
        for(auto&sel:opts){
         W mask[4]={};
         for(auto j:sel)for(int c=0;c<4;c++)mask[c]|=data->match[j][c];
         W any=0;
         for(int c=0;c<4;c++)any|=found[c]&=mask[c];
         if(!any)break;
        }
        for(int c=0;c<4;c++)for(W z0=found[c];z0;z0&=z0-1){
          int idx=bi*256+c*64+__builtin_ctzll(z0);if(idx>=(int)hits.size())break;
          auto &i=hits[idx];
          if(!ok(i.mask,acc)||UB.rem((z^i.z)&prefix).pivot()<0)continue;
         cerr<<dec<<"lefts "<<epoch<<" singles "<<hits.size()<<"\n";
         cout<<i.a<<i.b<<i.z<<"\n"<<a<<b<<z<<"\n";
         return 0;
       }
       }
       unsigned ix=hits.size();
       if(ix%256==0)blocks.push_back(new Block);
       for(int w=0;w<nword;w++)for(W z0=acc.x[w];z0;z0&=z0-1)
           blocks.back()->match[64*w+__builtin_ctzll(z0)][ix%256/64]|=1ULL<<(ix%64);
       hits.push_back({a,b,z,acc});
       if(hits.size()>=300000)return 2;
    }
    if(epoch%8192==8191)cerr<<dec<<"tried "<<epoch<<" singles "<<hits.size()<<"\n";
 }
 return 2;
}
