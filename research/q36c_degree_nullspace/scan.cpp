// pairsim (own tool, w_push34): run parent and child on identical inputs and identical measurement outcomes.
// usage: parent child hmrmap alog weights passes seed forced_coin target_hmr
// Profiles cycle: official distribution, all weights 0..35, weight 35, official distribution.
#include "../claude_dqi_debt_relocation_20261202/kmbm.h"
#include <algorithm>
#include <stdexcept>
#include <thread>
#include <atomic>
#include <mutex>
#include <chrono>
#include <cinttypes>
#include <cmath>
#include <array>
#include <set>
#include <unordered_map>
#include <fstream>
#include <limits>
#include <tuple>

static const int W = 36, LANES = 64 * W;
static u64 forced_op=123179212; static int forced_coin=-1;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static inline u64 mix(u64 z) { z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
struct Rng { u64 s; u64 next() { s += 0x9E3779B97F4A7C15ULL; return mix(s); } u32 below(u32 n) { return (u32)(((next() >> 32) * (u64)n) >> 32); } };

struct Run { std::vector<u64> q, b, ph; u64 tof = 0; };

// Degree signatures are inferred from independent random inputs in each weight
// stratum, NOT read from the input generator during circuit execution.
// Every emitted gate acts only on the actual circuit state. This is a candidate
// synthesizer, not an all-input proof; independent paired replay is mandatory.
static constexpr u64 ALL=(1ULL<<36)-1;
static constexpr u64 WANT=(1ULL<<0)|(1ULL<<2)|(1ULL<<4)|(1ULL<<14)|(1ULL<<20);
static constexpr u32 NOQ=900;
static const u32 wanted_weights[]={0,2,4,14,20};
struct Lit{std::vector<u32> qs;bool neg=false;};
struct Term{u64 at,sig;std::vector<Lit> ls;};
static int pc(u64 x){return __builtin_popcountll(x);}
static int cost(size_t n){if(n<=2)return 0;int c=1;for(size_t i=4;i<=n;i++)c=2+2*c;return c;}
struct Basis{
  std::array<u64,36> row{},comb{};
  std::vector<Term> ts;
  bool add(Term t){
    u64 r=t.sig,c=0;
    while(r){int p=__builtin_ctzll(r);
      if(row[p]){r^=row[p];c^=comb[p];}
      else{if(ts.size()>=36)throw std::runtime_error("basis overflow");
        row[p]=r;comb[p]=c^(1ULL<<ts.size());ts.push_back(std::move(t));return true;}
    }return false;
  }
  bool get(u64 r,std::vector<Term>& out)const{
    u64 c=0;while(r){int p=__builtin_ctzll(r);if(!row[p])return false;r^=row[p];c^=comb[p];}
    for(size_t j=0;j<ts.size();j++)if((c>>j)&1)out.push_back(ts[j]);return true;
  }
};
static u32 compress(u64 s){
  u32 r=0;for(int j=0;j<5;j++)if((s>>wanted_weights[j])&1)r|=1u<<j;return r;
}
static u64 expand(u32 s){
  u64 r=0;for(int j=0;j<5;j++)if((s>>j)&1)r|=1ULL<<wanted_weights[j];return r;
}
static u64 variation(u64 w){return w^(0ULL-(w&1ULL));}
// Dense quotient of wire values by within-degree variation.
// A kernel vector in this quotient is a parity of actual physical wires
// whose observed value depends only on degree, including arbitrarily masked
// degree bits that cannot be found by matching individual wires or pairs.
struct Scanner{
  const Run& r;u64 nops,next=0;
  std::set<std::vector<u64>> seen;
  Basis freebasis;
  std::array<Term,32> cubes{};
  std::array<bool,32> have{};
  bool active=false,free_done=false;
  u64 cuts=0,rels=0,max_local=0;
  std::vector<Term> solution;
  int solution_cost=1000000;
  Scanner(const Run& rr,u64 n):r(rr),nops(n){}
  const u64* q(u32 a)const{return &r.q[(size_t)a*W];}
  void touch(u32){}
  void begin(u64 at){active=true;next=at;freebasis.add({at,ALL,{}});flush(at);}
  void offer_cube(u64 at,u64 s,std::vector<Lit> ls){
    if(!s||(s&~WANT)||ls.size()>6)return;
    auto idx=compress(s);if(!idx)return;
    if(!have[idx]||cost(ls.size())<cost(cubes[idx].ls.size())||
       (cost(ls.size())==cost(cubes[idx].ls.size())&&ls.size()<cubes[idx].ls.size())){
      have[idx]=true;cubes[idx]={at,s,std::move(ls)};
      printf("CUBE at %llu signature %09llx degree %zu paid %d\n",(unsigned long long)at,(unsigned long long)s,cubes[idx].ls.size(),cost(cubes[idx].ls.size()));
    }
  }
  void search_cubes(u64 at,const std::vector<std::pair<u64,Lit>>& xs){
    struct Node{u64 s;std::vector<Lit> ls;};
    for(auto k:wanted_weights){
      std::vector<Node> beam={{ALL,{}}};
      for(size_t depth=1;depth<=6&&!beam.empty();depth++){
        std::vector<Node> n2;std::set<u64> sm;
        for(auto& n:beam)for(auto [s,l]:xs){
          bool positive=((s>>k)&1)!=0;u64 v=n.s&(positive?s:(ALL^s));
          if(v==n.s||!v||!sm.insert(v).second)continue;
          auto ls=n.ls;l.neg=!positive;ls.push_back(l);
          if(!(v&~WANT))offer_cube(at,v,ls);
          n2.push_back({v,std::move(ls)});
        }
        std::sort(n2.begin(),n2.end(),[](auto&a,auto&b){
          int na=pc(a.s&~WANT),nb=pc(b.s&~WANT);
          if(na!=nb)return na<nb;
          int pa=pc(a.s&WANT),pb=pc(b.s&WANT);
          return pa!=pb?pa>pb:a.s<b.s;
        });
        if(n2.size()>24)n2.resize(24);beam=std::move(n2);
      }
    }
  }
  void try_solution(){
    std::vector<Term> x;
    if(freebasis.get(WANT,x)){solution=std::move(x);solution_cost=0;free_done=true;return;}
    const int INF=1000000;
    std::array<int,32> dp;dp.fill(INF);dp[0]=0;
    std::array<u32,32> choices{};
    for(u32 a=1;a<32;a++)if(have[a]){
      auto old=dp;auto oldchoice=choices;
      for(u32 b=0;b<32;b++)if(old[b]<INF){
        u32 z=a^b;int c=old[b]+cost(cubes[a].ls.size());
        if(c<dp[z]){dp[z]=c;choices[z]=oldchoice[b]|(1u<<a);}
      }
    }
    for(u32 b=0;b<32;b++)if(dp[b]<solution_cost){
      std::vector<Term> x;if(!freebasis.get(WANT^expand(b),x))continue;
      for(u32 a=1;a<32;a++)if((choices[b]>>a)&1)x.push_back(cubes[a]);
      solution=std::move(x);solution_cost=dp[b];
      printf("COVER paid %d terms %zu rank %zu\n",solution_cost,solution.size(),freebasis.ts.size());
      if(!solution_cost){free_done=true;break;}
    }
  }
  static std::vector<u32> xorq(const std::vector<u32>& a,const std::vector<u32>& b){
    std::vector<u32> r;std::set_symmetric_difference(a.begin(),a.end(),b.begin(),b.end(),std::back_inserter(r));return r;
  }
  void flush(u64 at){
    if(!active||free_done||at>=nops||at<next)return;
    // Dense exact cuts in the immediate repayment neighborhood and a
    // coarser sweep through the remaining full suffix. Explicitly include
    // the prior #561 near-signature neighborhood.
    constexpr u64 center=123196871, lo=center-256, hi=center+256;
    u64 step=at<lo?64:(at<=hi?1:(at<center+65536?128:4096));
    next=at+step;
    if(at<lo&&next>lo)next=lo;
    ++cuts;
    struct Row{std::array<u64,W> v{};std::array<u64,15> c{};u64 sig=0;};
    std::vector<Row> rows;rows.reserve(900);
    std::array<int,LANES> pivot;pivot.fill(-1);
    std::map<u64,Lit> sig;
    for(u32 a=0;a<900;a++){
      Row x;x.c[a/64]=1ULL<<(a%64);
      for(int w=0;w<W;w++){u64 y=q(a)[w];x.sig|=(y&1ULL)<<w;x.v[w]=variation(y);}
      bool indep=false;
      for(int w=0;w<W&&!indep;w++)while(x.v[w]){
        size_t p=(size_t)w*64+__builtin_ctzll(x.v[w]);int id=pivot[p];
        if(id<0){pivot[p]=rows.size();rows.push_back(x);indep=true;break;}
        auto& y=rows[id];
        for(int j=w;j<W;j++)x.v[j]^=y.v[j];
        for(int j=0;j<15;j++)x.c[j]^=y.c[j];
        x.sig^=y.sig;
      }
      if(!indep&&x.sig&&x.sig!=ALL){
        Lit l;
        for(u32 j=0;j<900;j++)if((x.c[j/64]>>(j%64))&1)l.qs.push_back(j);
        if(l.qs.empty())throw std::runtime_error("nontrivial empty parity");
        auto it=sig.find(x.sig);
        if(it==sig.end()||l.qs.size()<it->second.qs.size())sig[x.sig]=std::move(l);
        rels++;
      }
    }
    max_local=std::max<u64>(max_local,sig.size());
    if(cuts%128==0){printf("DENSE_PROGRESS cuts %llu at %llu local_rel %zu global_rank %zu\n",(unsigned long long)cuts,(unsigned long long)at,sig.size(),freebasis.ts.size());fflush(stdout);}
    // Generate combinations of a small local independent degree basis. This
    // reveals masked binary coordinates and allows exact local products.
    std::array<u64,36> locrow{};std::vector<std::pair<u64,Lit>> loc;
    for(auto& [s,l]:sig){
      u64 v=s;while(v){int p=__builtin_ctzll(v);if(locrow[p])v^=locrow[p];else{locrow[p]=v;loc.push_back({s,l});break;}}
    }
    if(loc.size()<=7)for(u32 m=1;m<(1u<<loc.size());m++){
      u64 s=0;Lit l;
      for(size_t j=0;j<loc.size();j++)if((m>>j)&1){s^=loc[j].first;l.qs=xorq(l.qs,loc[j].second.qs);}
      if(s&&s!=ALL&&!l.qs.empty()){
        auto it=sig.find(s);if(it==sig.end()||l.qs.size()<it->second.qs.size())sig[s]=std::move(l);
      }
    }
    std::vector<u64> key;for(auto& x:sig)key.push_back(x.first);
    if(key.empty()||!seen.insert(key).second)return;
    std::vector<std::pair<u64,Lit>> xs(sig.begin(),sig.end());
    for(auto [s,l]:xs)if(freebasis.add({at,s,{l}})){
      printf("DENSE_BASIS at %llu signature %09llx rank %zu support %zu\n",(unsigned long long)at,(unsigned long long)s,freebasis.ts.size(),l.qs.size());
      if(l.qs.size()<=16){printf("WIRES");for(auto q:l.qs)printf(" %u",q);puts("");}
    }
    for(size_t i=0;i<xs.size();i++)for(size_t j=0;j<i;j++){
      auto s=xs[i].first&xs[j].first;if(s)freebasis.add({at,s,{xs[i].second,xs[j].second}});
    }
    try_solution();
    if(!free_done){
      if(xs.size()<=80)search_cubes(at,xs);
      else{
        std::sort(xs.begin(),xs.end(),[](auto&a,auto&b){
          int aa=std::min(pc(a.first&~WANT),pc((ALL^a.first)&~WANT));
          int bb=std::min(pc(b.first&~WANT),pc((ALL^b.first)&~WANT));
          return aa!=bb?aa<bb:a.first<b.first;
        });
        xs.resize(80);search_cubes(at,xs);
      }
      try_solution();
    }
  }
  bool write(const char* path){
    printf("DENSE_SCAN cuts %llu relations %llu max_local %llu distinct_sets %zu free_rank %zu best_paid %d\n",(unsigned long long)cuts,(unsigned long long)rels,(unsigned long long)max_local,seen.size(),freebasis.ts.size(),solution_cost);fflush(stdout);
    if(solution.empty()||solution_cost>128)return false;
    std::sort(solution.begin(),solution.end(),[](auto&a,auto&b){return a.at<b.at;});
    std::ofstream f(path);
    for(auto& t:solution){
      f<<t.at<<" "<<t.ls.size();
      for(auto& l:t.ls){f<<" "<<int(l.neg)<<" "<<l.qs.size();for(auto q:l.qs)f<<" "<<q;}
      f<<"\n";
    }
    return bool(f);
  }
};

static void simulate(const Kmb& K, Run& R, u64 seed, u64 pass, const std::vector<u64>* map, Scanner* sc=nullptr) {
  std::vector<u64>& q = R.q; std::vector<u64>& bits = R.b; std::vector<u64>& ph = R.ph;
  u64 top[W], cm[W]; for (int k = 0; k < W; k++) top[k] = ~0ULL;
  std::vector<std::vector<u64>> stk; std::vector<std::vector<u64>> pool;
  KDec d(K); KOp o; size_t hmr = 0; u64 tof = 0;
  auto bp = [&](u32 b) { return &bits[(size_t)b * W]; };
  while (d.next(o)) {
    const u64 i = d.i - 1;
    if (o.base == OP_POP) {
      if (o.op & 128) { stk.emplace_back(top, top + W); const u64* b = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) top[k] &= b[k] ^ inv; }
      else if (!stk.empty()) { memcpy(top, stk.back().data(), 8 * W); stk.pop_back(); }
      if(sc&&sc->active&&stk.empty())sc->flush(i+1);
      continue;
    }
    if (o.hascond) { const u64* b = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) cm[k] = top[k] & (b[k] ^ inv); }
    else memcpy(cm, top, 8 * W);
    u64* a = o.nq >= 1 ? &q[(size_t)o.q[0] * W] : nullptr;
    u64* c1 = o.nq >= 2 ? &q[(size_t)o.q[1] * W] : nullptr;
    u64* c2 = o.nq >= 3 ? &q[(size_t)o.q[2] * W] : nullptr;
    switch (o.base) {
      case OP_CCX: for (int k = 0; k < W; k++) { c2[k] ^= a[k] & c1[k] & cm[k]; tof += __builtin_popcountll(cm[k]); } break;
      case OP_CCZ: for (int k = 0; k < W; k++) { ph[k] ^= a[k] & c1[k] & c2[k] & cm[k]; tof += __builtin_popcountll(cm[k]); } break;
      case OP_CSWAP: for (int k = 0; k < W; k++) { const u64 y = (c1[k] ^ c2[k]) & a[k] & cm[k]; c1[k] ^= y; c2[k] ^= y; tof += __builtin_popcountll(cm[k]); } break;
      case OP_CX: for (int k = 0; k < W; k++) c1[k] ^= a[k] & cm[k]; break;
      case OP_CZ: for (int k = 0; k < W; k++) ph[k] ^= a[k] & c1[k] & cm[k]; break;
      case OP_SWAP: for (int k = 0; k < W; k++) { const u64 y = (a[k] ^ c1[k]) & cm[k]; a[k] ^= y; c1[k] ^= y; } break;
      case OP_Z: for (int k = 0; k < W; k++) ph[k] ^= a[k] & cm[k]; break;
      case OP_X: for (int k = 0; k < W; k++) a[k] ^= cm[k]; break;
      case OP_R: for (int k = 0; k < W; k++) a[k] &= ~cm[k]; break;
      case OP_NEG: for (int k = 0; k < W; k++) ph[k] ^= cm[k]; break;
      case OP_BS0: { u64* b = bp(o.bit); for (int k = 0; k < W; k++) b[k] &= ~cm[k]; } break;
      case OP_BS1: { u64* b = bp(o.bit); for (int k = 0; k < W; k++) b[k] |= cm[k]; } break;
      case OP_BINV: { u64* b = bp(o.bit); for (int k = 0; k < W; k++) b[k] ^= cm[k]; } break;
      case OP_HMR: {
        if (map && hmr >= map->size()) throw std::runtime_error("short HMR map");
        const u64 key = map ? (*map)[hmr] : i; hmr++;
        const u64 base = mix(seed ^ (pass * 0x2545F4914F6CDD1DULL)) + key * 0xD1B54A32D192ED03ULL;
        u64* b = bp(o.bit);
        for (int k = 0; k < W; k++) { const u64 r = (key==forced_op && forced_coin>=0) ? (forced_coin ? ~0ULL : 0ULL) : mix(base + (u64)k * 0x9E3779B97F4A7C15ULL); ph[k] ^= a[k] & r & cm[k]; a[k] &= ~cm[k]; b[k] = (b[k] & ~cm[k]) | (r & cm[k]); }
      } break;
      default: fprintf(stderr, "unknown op %u\n", o.base); exit(3);
    }
    if(sc){
      if(i==forced_op){
        if(o.base!=OP_HMR||o.q[0]!=78||o.hascond||!stk.empty())throw std::runtime_error("wrong target HMR");
        sc->begin(i+1);
      }else if(sc->active&&!sc->free_done){
        switch(o.base){
          case OP_X:case OP_R:case OP_HMR:sc->touch(o.q[0]);break;
          case OP_CX:sc->touch(o.q[1]);break;
          case OP_CCX:sc->touch(o.q[2]);break;
          case OP_SWAP:sc->touch(o.q[0]);sc->touch(o.q[1]);break;
          case OP_CSWAP:sc->touch(o.q[1]);sc->touch(o.q[2]);break;
          default:break;
        }
        if(stk.empty())sc->flush(i+1);
      }
    }
  }
  if (!stk.empty() || (map && hmr!=map->size())) throw std::runtime_error("unbalanced scope or HMR map mismatch");
  R.tof = tof;
}

int main(int argc, char** argv) {
  if (argc != 11) { fprintf(stderr, "usage: parent child hmrmap alog weights passes seed forced_coin(-1|0|1) target_hmr\n"); return 1; }
  const double t0 = now();
  Kmb P, C; P.load(argv[1]); C.load(argv[2]);
  std::vector<u64> map; { FILE* f = fopen(argv[3], "rb"); u64 v; while (fread(&v, 8, 1, f) == 1) map.push_back(v); fclose(f); }
  std::vector<u32> alog; { FILE* f = fopen(argv[4], "r"); u32 v; while (fscanf(f, "%u", &v) == 1) alog.push_back(v); fclose(f); }
  if (alog.size() != 4095) { fprintf(stderr, "antilog size %zu\n", alog.size()); return 2; }
  std::vector<u32> lg(4096, 0); for (u32 k = 0; k < 4095; k++) lg[alog[k]] = k;
  std::vector<double> cdf; { FILE* f = fopen(argv[5], "r"); double v, s = 0; while (fscanf(f, "%lf", &v) == 1) { s += v; cdf.push_back(s); } fclose(f); for (double& x : cdf) x /= s; }
  const u64 passes = strtoull(argv[6], nullptr, 10), seed = strtoull(argv[7],nullptr,10); forced_coin=atoi(argv[8]);
  // argv[9] selects the first target measurement operation, zero-based.
  forced_op=strtoull(argv[9],nullptr,10);
  const int NT=1; if(passes!=1 || forced_coin != 1 || P.nq!=900 || C.nq!=900 || P.regs!=C.regs || cdf.size()!=36) return 3;
  std::vector<u32> sq, eb;
  for (int i = 0; P.regs.count("S" + std::to_string(i)); i++) for (u32 id : P.regs["S" + std::to_string(i)]) sq.push_back(id & 0x7fffffffu);
  for (int j = 0; P.regs.count("E" + std::to_string(j)); j++) for (u32 id : P.regs["E" + std::to_string(j)]) eb.push_back(id & 0x7fffffffu);
  if(sq.size()!=840 || eb.size()!=49140) return 3;
  std::vector<u8> isS(P.nq, 0); for (u32 s : sq) isS[s] = 1;
  std::atomic<u64> nextPass{0};
  std::mutex mu;
  u64 lanes = 0, pf = 0, cf = 0, conly = 0, ponly = 0, ptof = 0, ctof = 0, pv=0, cv=0, pp=0, cp=0, qdiff=0, phdiff=0, anydiff=0, ediff=0; double lastLog = now();
  auto worker = [&]() {
    Run rp, rc;
    std::vector<u64> syn((size_t)sq.size() * W), mk((size_t)eb.size() * W), phx(W);
    for (;;) {
      const u64 pass = nextPass++; if(pass>=passes) break;
      Rng g{mix(seed + pass * 0x100000001B3ULL)};
      for (auto& v : mk) v = g.next();
      std::fill(syn.begin(), syn.end(), 0); std::fill(phx.begin(), phx.end(), 0);
      std::vector<u32> pos; std::vector<u8> used(4095, 0);
      for (int s = 0; s < LANES; s++) {
        int k=s/64; // 64 independently sampled inputs for each exact weight
        const int w = s >> 6; const u64 bit = 1ULL << (s & 63);
        pos.clear();
        while ((int)pos.size() < k) { const u32 p = g.below(4095); if (!used[p]) { used[p] = 1; pos.push_back(p); } }
        u32 S[70] = {0};
        for (u32 p : pos) {
          used[p] = 0;
          const u32 v = 1 + g.below(4095);
          u32 e = (lg[v] + p) % 4095; // S_0 = sum e_j alpha^j; checked against official verifier
          for (int i = 0; i < 70; i++) { S[i] ^= alog[e]; e += p; if (e >= 4095) e -= 4095; }
          u32 par = 0; for (int bb = 0; bb < 12; bb++) if ((v >> bb) & 1) par ^= (mk[(size_t)(p * 12 + bb) * W + w] >> (s & 63)) & 1;
          if (par) phx[w] ^= bit;
        }
        for (int i = 0; i < 70; i++) for (int bb = 0; bb < 12; bb++) if ((S[i] >> bb) & 1) syn[(size_t)(i * 12 + bb) * W + w] |= bit;
      }
      auto run = [&](const Kmb& K, Run& R, const std::vector<u64>* m,Scanner* sc=nullptr) {
        R.q.assign((size_t)K.nq * W, 0); R.b.assign((size_t)(K.nb + 16) * W, 0); R.ph.assign(W, 0);
        for (size_t k = 0; k < sq.size(); k++) memcpy(&R.q[(size_t)sq[k] * W], &syn[k * W], 8 * W);
        for (size_t k = 0; k < eb.size(); k++) memcpy(&R.b[(size_t)eb[k] * W], &mk[k * W], 8 * W);
        simulate(K, R, seed ^ 0xC0FFEE, pass, m, sc);
      };
      run(P, rp, nullptr); Scanner scanner(rc,C.nops); run(C, rc, &map, &scanner);
      for(int w=0;w<W;w++){u64 x=rp.ph[w]^rc.ph[w];printf("DEGREE %d mismatch %d/64\n",w,pc(x));if(x!=(((WANT>>w)&1)?~0ULL:0ULL))throw std::runtime_error("weight signature not reproduced");}
      if(!scanner.write(argv[10]))throw std::runtime_error("no bounded degree phase cover");
      // Compare raw output even when both parent and child are already wrong.
      auto val = [&](const Run& R, int w) {
        u64 f=0;
        for(size_t k=0;k<sq.size();k++) f |= R.q[(size_t)sq[k]*W+w] ^ syn[k*W+w];
        for(u32 q=0;q<P.nq;q++) if(!isS[q]) f |= R.q[(size_t)q*W+w];
        return f;
      };
      std::lock_guard<std::mutex> lk(mu);
      lanes += LANES; ptof += rp.tof; ctof += rc.tof;
      u64 batchpv=0,batchcv=0,batchpp=0,batchcp=0,batchqd=0,batchpd=0;
      for(int w=0;w<W;w++){
        u64 vp=val(rp,w),vc=val(rc,w),ap=rp.ph[w]^phx[w],ac=rc.ph[w]^phx[w];
        u64 f=vp|ap,g=vc|ac,dq=0,dp=rp.ph[w]^rc.ph[w],de=0;
        for(u32 q=0;q<P.nq;q++) dq |= rp.q[(size_t)q*W+w]^rc.q[(size_t)q*W+w];
        auto pop=[](u64 a){return (u64)__builtin_popcountll(a);};
        batchpv+=pop(vp); batchcv+=pop(vc); batchpp+=pop(ap&~vp); batchcp+=pop(ac&~vc);
        batchqd+=pop(dq); batchpd+=pop(dp);
        for(u32 bit:eb) de |= rp.b[(size_t)bit*W+w]^rc.b[(size_t)bit*W+w];
        ediff+=pop(de); anydiff+=pop(dq|dp|de); pf+=pop(f);cf+=pop(g);conly+=pop(g&~f);ponly+=pop(f&~g);
      }
      pv+=batchpv;cv+=batchcv;pp+=batchpp;cp+=batchcp;qdiff+=batchqd;phdiff+=batchpd;
      printf("BATCH %llu shots %d profile %s parent_value %llu child_value %llu parent_phase %llu child_phase %llu qdiff %llu phdiff %llu mean_paid %.6f %.6f\n",
        (unsigned long long)pass,LANES,pass%4==1?"all_weight":pass%4==2?"weight35":"official_distribution",
        (unsigned long long)batchpv,(unsigned long long)batchcv,(unsigned long long)batchpp,(unsigned long long)batchcp,(unsigned long long)batchqd,(unsigned long long)batchpd,(double)rp.tof/LANES,(double)rc.tof/LANES);
      fflush(stdout);
      static bool told = false;
      if (conly && !told) { told = true; printf("CHILD-ONLY failure first seen at pass %" PRIu64 "\n", pass); fflush(stdout); }
      if (now() - lastLog > 300) {
        lastLog = now();
        printf("[%.0fs] shots %" PRIu64 " parent fail %" PRIu64 " child fail %" PRIu64 " child-only %" PRIu64 " parent-only %" PRIu64 " mean paid parent %.2f child %.2f\n",
               now() - t0, lanes, pf, cf, conly, ponly, (double)ptof / lanes, (double)ctof / lanes);
        fflush(stdout);
      }
    }
  };
  std::vector<std::thread> th; for (int t = 0; t < NT; t++) th.emplace_back(worker);
  for (auto& t : th) t.join();
  printf("FINAL shots %" PRIu64 " parent fail %" PRIu64 " child fail %" PRIu64 " child-only %" PRIu64 " parent-only %" PRIu64 " mean paid parent %.3f child %.3f saving %.3f\n",
         lanes, pf, cf, conly, ponly, (double)ptof / lanes, (double)ctof / lanes, ((double)ptof - (double)ctof) / lanes);
  printf("STRICT parent_value %" PRIu64 " child_value %" PRIu64 " parent_phase %" PRIu64 " child_phase %" PRIu64 " raw_quantum_diff %" PRIu64 " raw_phase_diff %" PRIu64 " external_classical_diff %" PRIu64 " anydiff %" PRIu64 "\n",pv,cv,pp,cp,qdiff,phdiff,ediff,anydiff);
  if(lanes!=passes*LANES || qdiff || ediff || ctof>=ptof) return 4;
  return 0;
}
