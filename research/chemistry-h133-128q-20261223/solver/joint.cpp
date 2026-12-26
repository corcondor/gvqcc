// Exact Boolean factorization on <= 256 coordinates. U contains 1.
// Find c in T outside A, then x,y in U vanishing on c whose union is ~c.
// Accordingly a=1+x and b=1+y produce c with exactly one AND.
#include <bits/stdc++.h>
#include <immintrin.h>
using namespace std;
using W=uint64_t;
struct V {
 W v[4]={};
 V operator^(V b) const {V r;for(int i=0;i<4;i++)r.v[i]=v[i]^b.v[i];return r;}
 V operator&(V b) const {V r;for(int i=0;i<4;i++)r.v[i]=v[i]&b.v[i];return r;}
 int wt()const {int r=0;for(W a:v)r+=__builtin_popcountll(a);return r;}
 bool bit(int i)const{return v[i/64]>>(i%64)&1;}
 int pivot()const{for(int j=0;j<4;j++)if(v[j])return 64*j+__builtin_ctzll(v[j]);return -1;}
};
ostream &operator<<(ostream&o,V b){for(W t:b.v)o<<hex<<t<<" ";return o;}
struct Basis {
 V x[256],rep[256];
 bool add(V a,V b={}) {
    int p;
    while((p=a.pivot())>=0){
        if(!x[p].bit(p)){x[p]=a;rep[p]=b;return true;}
        a=a^x[p];b=b^rep[p];
    }
    return false;
 }
 bool outside(V a){
    int p;
    while((p=a.pivot())>=0){
      if(!x[p].bit(p))return true;
      a=a^x[p];
    }
    return false;
 }
};
mt19937_64 gen;
V ca,cb,cc,freepos,patch;
vector<V>ka,kb,kc;
Basis prior;
bool restrict_to(V support,V &value,vector<V>&K, V wanted){
    Basis B;
    int n=0;
    for(V x:K){
        V z=x&support;
        int p;
        while((p=z.pivot())>=0&&B.x[p].bit(p)){z=z^B.x[p];x=x^B.rep[p];}
        if(p<0)K[n++]=x;
        else{B.x[p]=z;B.rep[p]=x;}
    }
    K.resize(n);
    V miss=support&(value^wanted);
    int p;
    while((p=miss.pivot())>=0){
      if(!B.x[p].bit(p))return false;
      miss=miss^B.x[p];value=value^B.rep[p];
    }
    return true;
}
bool lift(V cover,V b,const vector<V>&K,V a,V c){
    Basis B;
    for(V x:K)B.add(x&cover,x);
    V rem=cover&b;int p;
    while((p=rem.pivot())>=0){
        if(!B.x[p].bit(p))return false;
        rem=rem^B.x[p];b=b^B.rep[p];
    }
    assert(((a&b)^c).wt()==0);
    cout<<a<<b<<"\n";
    return true;
}
// Compress only the coordinates of the dry mask at which a is set.
bool shortlift(V cover,V b,const vector<V>&K,V a,V c){
    unsigned shifts[4]={};
    for(int j=1;j<4;j++)shifts[j]=shifts[j-1]+__builtin_popcountll(cover.v[j-1]);
    auto pack=[&](V x){
        W r=0;
        for(int j=0;j<4;j++)r|=_pext_u64(x.v[j],cover.v[j])<<shifts[j];
        return r;
    };
    W piv[64]={};
    for(V x:K){
        W z=pack(x);
        while(z){
            W &p=piv[__builtin_ctzll(z)];
            if(!p){p=z;break;}
            z^=p;
        }
    }
    W h=pack(b);
    while(h){
        W p=piv[__builtin_ctzll(h)];
        if(!p)return false;
        h^=p;
    }
    return lift(cover,b,K,a,c);
}
bool match(V c){
    V a=ca,b=cb;
    auto A=ka,B=kb;
    V support=c&freepos;
    if(!restrict_to(support^patch,a,A,c)||!restrict_to(support,b,B,c))return false;
    if(A.size()>B.size()){A.swap(B);swap(a,b);}
    int da=A.size(),db=B.size();
    V dry=support^freepos;
    int count=1<<min(da,20);
    shuffle(A.begin(),A.end(),gen);
    for(V t:A)if(gen()&1)a=a^t;
    for(int i=0;i<count;i++){
        if(i)a=a^A[__builtin_ctz(i)];
        V z=a&dry;
        if(z.wt()<=min(37,db+20)&&shortlift(z,b,B,a,c)){
           cerr<<"support="<<support.wt()<<" da="<<da<<" db="<<db<<" i="<<i;return true;
        }
    }
    return false;
}
int main(){
    int a,b,c,n;W seed;
    cin>>a>>b>>c>>n>>seed;gen.seed(seed);
    auto read=[](){V r;for(auto&z:r.v)cin>>hex>>z;return r;};
    ca=read();cb=read();cc=read();freepos=read();patch=read();
    for(int i=0;i<a;i++)ka.push_back(read());
    for(int i=0;i<b;i++)kb.push_back(read());
    for(int i=0;i<c;i++)kc.push_back(read());
    for(int i=0;i<n;i++)prior.add(read());
    assert(cin);
    vector<int>pos;
    for(int i=0;i<256;i++)if(freepos.bit(i))pos.push_back(i);

    set<array<W,4>> tried;
    int rounds=2,tries=n<73?23:9;
    const int cap=clamp(76-c,29,34);
    for(int round=0;round<rounds;round++){
        vector<pair<int,V>> best;
        for(int trial=0;trial<tries;trial++){
            vector<V>L=kc;V m=cc;int i=0;
            shuffle(pos.begin(),pos.end(),gen);
            for(int p:pos){
                int j=i;while(j<c&&!L[j].bit(p))j++;
                if(j==c)continue;
                swap(L[i],L[j]);if(m.bit(p))m=m^L[i];
                for(int h=0;h<c;h++)if(h!=i&&L[h].bit(p))L[h]=L[h]^L[i];
                if(++i==c)break;
            }
            assert(i==c);
            auto test=[&](const V&x){
               int k=(x&freepos).wt();
               if(k>cap||k>73-c+4)return;
               if(!prior.outside(x))return;
               if(!tried.insert({x.v[0],x.v[1],x.v[2],x.v[3]}).second)return;
               best.push_back({k,x});
            };
            test(m);
            for(i=0;i<c;i++){
              test(m^L[i]);
              for(int j=0;j<i;j++){
                V h=m^L[i]^L[j];test(h);
                for(int k=0;k<j;k++){
                    V v=h^L[k];test(v);
                    if(n<77 && c<47)for(int l=0;l<k;l++)test(v^L[l]);
                }
              }
            }
        }
        sort(best.begin(),best.end(),[](const auto&u,const auto&v){return u.first<v.first;});
        cerr<<" "<<best.size()<<"@";
        if(!best.empty())cerr<<best[0].first;
        for(auto [w,x]:best){
            if(match(x))return 0;
        }
    }
    return 2;
}
