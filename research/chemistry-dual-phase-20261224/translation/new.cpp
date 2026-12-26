// Generate candidate 22-dimensional dual certificates for the translated 128 by 8 table.
// At a fixed A={a_i} and external z, enumerate A_c={a_i+c_i*z} for all 2048 c.
// Score each c by the number of available (u,v,t) triples at six low directions.
#include <algorithm>
#include <string>
#include <set>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <random>
#include <vector>
using namespace std;
using W=uint32_t;
constexpr W rhs=1U<<30, mask=rhs-1;
constexpr int C=1<<11;
struct Constraint {
    W r[30]{};
    int rank=0;
    bool add(W x) {
        while (x&mask) {
            int i=__builtin_ctz(x);
            if (r[i]) x^=r[i];
            else {r[i]=x;rank++;return true;}
        }
        return !x;
    }
    // Evaluate t for a given choice of the free coordinates.
    W solve(W t) const {
        for (int i=29;i>=0;--i) if (r[i]) t |= W(__builtin_parity(r[i]&t))<<i;
        return t&mask;
    }
    int ker(W k[]) const {
        int n=0;
        for (int i=0;i<30;i++) if (!r[i]) k[n++]=solve(1U<<i);
        return n;
    }
};
using Low=array<W,128>;
using Space=array<Low,11>;
using Dual=vector<Low>;
Dual Z[2];
const int U[6]={8,16,24,32,64,96};
struct Basis {
    W r[31]{};
    bool add(W x) {
        while(x){int i=__builtin_ctz(x);if(r[i])x^=r[i];else{r[i]=x;return true;}}
        return false;
    }
};
struct Candidate {
    W words[2][11]{};
    Low z{};
    Space P[2]{};
    W outside;
    int side;
    void randomize(mt19937 &rng) {
        for (int s=0;s<2;s++){
            W m=(1U<<Z[s].size())-1;
            Basis b{};
            for(int i=0;i<11;i++){
                W x;
                do x=rng()&m;while(!b.add(x));
                words[s][i]=x;
            }
        }
        init();
    }
    static Low lin(int s,W x) {
        Low l{};
        while(x){
            int j=__builtin_ctz(x);x&=x-1;
            for(int i=1;i<128;i++)l[i]^=Z[s][j][i];
        }
        return l;
    }
    void init(){
        for(int s=0;s<2;s++)for(int i=0;i<11;i++)P[s][i]=lin(s,words[s][i]);
    }
    void extend(int s,W x){side=s;outside=x;z=lin(s,x);}
    void replace(int c){
        for(int i=0;i<11;i++)if(c>>i&1){
            words[side][i]^=outside;
            for(int j=1;j<128;j++)P[side][i][j]^=z[j];
        }
    }
    void output()const{
        for(int s=0;s<2;s++)for(W x:words[s])cout<<' '<<x;
    }
    vector<W> external(int s) const {
        Basis b{};
        for(W x:words[s])b.add(x);
        vector<W> ext;
        for(int i=0;i<(int)Z[s].size();i++)if(b.add(1U<<i))ext.push_back(1U<<i);
        vector<W> all{0};
        for(W x:ext){int n=all.size();for(int j=0;j<n;j++)all.push_back(all[j]^x);}
        all.erase(all.begin());return all;
    }
};
struct Counts {
    int cnt[6]{};
    int score(int cap=19)const {
        int val=0;
        for(int i=0;i<6;i+=3){
            int total=0;
            for(int j=0;j<3;j++)total+=min(cnt[i+j],cap);
            val+=min(total,49);
        }
        return val;
    }
    int raw() const {int n=0;for(int x:cnt)n+=x;return n;}
};
inline W dot(const Space &P,int pt,W t) {
    W r=0;
    for(int i=0;i<11;i++)r|=W(__builtin_parity(P[i][pt]&t))<<i;
    return r;
}
// The fixed dual space constrains all t. For the moving space, split into
// four cases by alpha=<z(u),t>, beta=<z(v),t>. When (alpha,beta)!=0,
// exactly one c may survive, recovered from the nonzero side.
void histogram(const Candidate &q, Counts ct[], bool raw=false) {
    const auto &A=q.P[q.side],&B=q.P[1-q.side];const auto &z=q.z;
    for(int i=0;i<6;i++){
        int u=U[i];int common=0;int loccnt[C]{},stamp[C]{};
        Constraint start{};
        for(const auto &b:B)start.add(b[u]);
        for(int v=1;v<128;v++)if((v&7)&&v<(v^u)){
            Constraint fixed=start;
            for(const auto &b:B)fixed.add(b[v]);
            int offset=0;
            // For fixed (u,v,c), d independent kernel vectors generate
            // 2^d-1 nonzero t. Count dimension by crossing powers of two.
            auto add=[&](int c) {
                if (raw) { ct[c].cnt[i]++; return; }
                if (stamp[c]!=v) { stamp[c]=v; loccnt[c]=offset; }
                if (__builtin_popcount(++loccnt[c])==1) ct[c].cnt[i]++;
            };
            for(int mode=0;mode<4;mode++){
                int a=mode&1,b=mode>>1;
                Constraint con=fixed;
                if(!con.add(z[u]|(a?rhs:0))||!con.add(z[v]|(b?rhs:0)))continue;
                if(!mode){
                    for(const auto &p:A){con.add(p[u]);con.add(p[v]);}
                    offset=(1<<(30-con.rank))-1;
                    common+=raw ? offset : 30-con.rank;
                    continue;
                }
                int pt=(a?v:0)^(b?u:0);bool ok=true;
                for(const auto &p:A)if(!con.add(p[pt])){ok=false;break;}
                if(!ok)continue;
                W k[30],d[30];int n=con.ker(k),loc=a?u:v;
                W c=dot(A,loc,con.solve(rhs));
                for(int t=0;t<n;t++)d[t]=dot(A,loc,k[t]);
                int num=1<<n;
                add(c);
                for(int t=1;t<num;t++){
                    c^=d[__builtin_ctz(t)];
                    add(c);
                }
            }
        }
        for(int c=0;c<C;c++)ct[c].cnt[i]+=common;
    }
}

// Recompute rank on the shortlisted dual pairs. X has 4*30 bits, Y has 3*30.
using I=__uint128_t;
struct RowSpan{
    I R[120]{};
    int n=0;
    static inline int bit(I x){
        return (uint64_t)x? __builtin_ctzll(x):64+__builtin_ctzll(x>>64);
    }
    void add(int u,W t){
        I x=0;
        while(u){x|=I(t)<<(30*__builtin_ctz(u));u&=u-1;}
        while(x){
            int j=bit(x);
            if(!R[j]){R[j]=x;n++;break;}
            x^=R[j];
        }
    }
};
struct Quality{
    int x=0,y=0;
    int score()const{return min(x,y)*256+x+y;}
};
Quality check(Candidate &q){
    RowSpan X,Y;
    for(int i=0;i<6;i++){
        int u=U[i];
        Constraint start{};
        for(const auto &b:q.P[i/3])start.add(b[u]);
        for(int v=1;v<128;v++)if((v&7)&&v<(v^u)){
            Constraint F=start;
            for(auto &s:q.P){
                for(auto &p:s){F.add(p[v]);if(F.rank==30)break;}
                if(F.rank==30)break;
            }
            if(F.rank==30)continue;
            W K[30];int n=F.ker(K);
            for(int j=0;j<n;j++){X.add(u>>3,K[j]);Y.add(v&7,K[j]);}
        }
    }
    return {X.n,Y.n};
}
void emit(Candidate &q,int seed,int round,int c,Counts &cnt) {
    cout<<seed<<' '<<round<<' '<<q.side<<' '<<q.outside<<' '<<c;
    for(int x:cnt.cnt)cout<<' '<<x;
    q.output();cout<<endl;
}

// Draw a pair of independent swap indices per generator word. Explicitly
// define the shuffle so that replay does not depend on std::shuffle.
void permute(vector<W> &v, mt19937 &rng){
    assert(v.size()%2==1);
    for(W i=1;i<v.size();i+=2){
        W n=(i+1)*(i+2);
        uint64_t p;
        do p=uint64_t(rng())*n; while(W(p)<W(-n)%n);
        W j=p>>32;
        swap(v[i],v[j/(i+2)]);
        swap(v[i+1],v[j%(i+2)]);
    }
}
struct Search {
    int seed;
    bool raw;
    int threshold;
    int floor_rank;
    int round_count;
    int serial=0;
    // A candidate can appear repeatedly when two exchanges are inverses.
    set<array<W,22>> seen;
    void refine(Candidate q) {
        mt19937 rng(seed ^ ++serial);
        Quality orig=check(q);
        if(min(orig.x,orig.y)<floor_rank)return;
        for(int round=0; round<round_count; ++round){
            int best=0,bc=0,bs=0;
            W bz=0;
            for(int side=0;side<2;side++){
                auto ext=q.external(side);
                permute(ext,rng);
                ext.resize(24);for(W z:ext){
                    q.extend(side,z);
                    Counts ct[C]{};
                    histogram(q,ct);
                    for(int c=1;c<C;c++){
                        int w=ct[c].score();
                        if(w<max(best>>8,floor_rank-4))continue;
                        q.replace(c);
                        Quality qual=check(q);
                        if(qual.score()>best){
                            best=qual.score();
                            bc=c;
                            bs=side;
                            bz=z;
                        }
                        if(min(qual.x,qual.y)>=90){
                            array<W,22> signature;
                            for(int i=0;i<22;i++)signature[i]=q.words[i/11][i%11];
                            if(seen.insert(signature).second)emit(q,seed,round,c,ct[c]);
                        }
                        q.replace(c);
                    }
                }
            }
            if(!bc)break;
            q.extend(bs,bz);
            q.replace(bc);
        }
    }
    // Alternate sides and check two randomly selected external directions.
    // Re-evaluate both sides on 24 shuffled directions after passing the filter.
    void run(){
        mt19937 rng(seed);
        Candidate q;
        q.randomize(rng);
        for(int round=0;round<6;round++){
            int side=(seed+round)&1;
            auto ext=q.external(side);
            permute(ext,rng);
            int best=-1,bc=-1;
            W bz=0;
            for(int a=0;a<2;a++){
                q.extend(side,ext[a]);
                Counts ct[C]{};
                histogram(q,ct,raw);
                int mx=-1;
                for(int c=1;c<C;c++){
                    int w=ct[c].score(),n=ct[c].raw();
                    int score=w*256+min(255,n);
                    if(score>best){best=score;bc=c;bz=ext[a];}
                    if(w>=threshold&&(!raw||score>mx)){
                        mx=score;
                        Candidate result=q;
                        result.replace(c);
                        refine(result);
                    }
                }
            }
            if(bc<0)break;
            q.extend(side,bz);
            q.replace(bc);
        }
    }
};
int main(int argc,char**argv){
    if(argc!=7){
        cerr<<"usage: search FIRST COUNT RAW THRESHOLD FLOOR ROUNDS\n";
        return 2;
    }
    for(auto &s:Z){
        int n;
        if(!(cin>>n)||n<20||n>28)return 3;
        s.resize(n);
        for(auto &v:s){
            W a[7];
            for(auto &x:a)if(!(cin>>x))return 4;
            for(int j=1;j<128;j++)v[j]=v[j&(j-1)]^a[__builtin_ctz(j)];
        }
    }
    int first=stoi(argv[1]),count=stoi(argv[2]);
    for(int seed=first;seed<first+count;seed++){
        Search s{seed,bool(stoi(argv[3])),stoi(argv[4]),stoi(argv[5]),stoi(argv[6]),0,{}};
        s.run();
    }
}
