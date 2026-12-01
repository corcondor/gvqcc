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
#include <deque>
#include <fstream>
#include <numeric>
#include <limits>
#include <array>
#include <set>
#include <tuple>

static const int W = 16, LANES = 64 * W;
static u64 forced_op=123179212; static int forced_coin=-1;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static inline u64 mix(u64 z) { z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
struct Rng { u64 s; u64 next() { s += 0x9E3779B97F4A7C15ULL; return mix(s); } u32 below(u32 n) { return (u32)(((next() >> 32) * (u64)n) >> 32); } };

struct Run { std::vector<u64> q, b, ph; u64 tof = 0; };
struct Feature { u64 at; char kind; u32 a,b; std::vector<u64> samples; u32 c=0; };
static std::vector<u64> cuts;
static std::vector<u32> workq;
static std::vector<std::vector<Feature>> fs;
static std::vector<u64> residual;
static const u32 special[]={418,479,509,661};
static void snapshot(size_t cut,u64 at,const Run& R,const std::deque<u32>& recent,u64 pass){
  auto& f=fs[cut];
  if(pass==0){
    auto add=[&](char k,u32 a=0,u32 b=0){f.push_back({at,k,a,b,{}});};
    add('N');
    for(u32 q=0;q<900;q++)add('Q',q);
    if(cut==6) for(size_t a=0;a<workq.size();a++)for(size_t b=a+1;b<workq.size();b++)add('C',workq[a],workq[b]);
    for(u32 h:recent){add('H',h);for(u32 q:special)add('J',h,q);}
  }
  for(auto& x:f){
    if(x.at!=at || x.samples.size()!=pass*W)throw std::runtime_error("non-deterministic cut");
    for(int k=0;k<W;k++){
      u64 v=~0ULL;
      if(x.kind=='Q')v=R.q[(size_t)x.a*W+k];
      else if(x.kind=='C')v=R.q[(size_t)x.a*W+k]&R.q[(size_t)x.b*W+k];
      else if(x.kind=='H')v=R.b[(size_t)x.a*W+k];
      else if(x.kind=='J')v=R.b[(size_t)x.a*W+k]&R.q[(size_t)x.b*W+k];
      x.samples.push_back(v);
    }
  }
}
// The target is the actual parent/child phase difference, NOT an inferred measured
// value. All generated predicates are implementable phase-only gates.
// Feature selection is based exclusively on training lanes. Holdout is never used
// to select features or fit coefficients.
static u64 pc(u64 x){return __builtin_popcountll(x);}
static std::array<u64,36> weight_n{},weight_bad{};
static std::vector<Feature*> wires(size_t t){
  std::vector<Feature*> v(900,nullptr);
  for(auto& x:fs[t])if(x.kind=='Q')v[x.a]=&x;
  for(auto*x:v)if(!x)throw std::runtime_error("wire missing");
  return v;
}
static std::vector<u32> rank_flags(const std::vector<Feature*>& w,size_t tw){
  std::vector<u64> full(tw,~0ULL);
  std::vector<u32> selected;
  auto rank=[&](const std::vector<u64>& mask){
    double n=0,p=0;
    for(size_t j=0;j<tw;j++){n+=pc(mask[j]);p+=pc(mask[j]&residual[j]);}
    std::vector<std::pair<double,u32>> scores;
    if(!n || p==0 || p==n)return scores;
    for(u32 q=0;q<w.size();q++){
      double k=0,a=0;
      for(size_t j=0;j<tw;j++){u64 v=mask[j]&w[q]->samples[j];k+=pc(v);a+=pc(v&residual[j]);}
      if(k==0 || k==n)continue;
      double d=a*n-p*k;
      double score=d*d/(k*(n-k)*n*n);
      if(score>0)scores.push_back({score,q});
    }
    std::sort(scores.begin(),scores.end(),[](auto&a,auto&b){return a.first==b.first?a.second<b.second:a.first>b.first;});
    return scores;
  };
  auto admit=[&](u32 q){
    for(auto p:selected){
      bool eq=true,ne=true;
      for(size_t j=0;j<tw&&(eq||ne);j++){u64 a=w[q]->samples[j],b=w[p]->samples[j];eq&=a==b;ne&=a==~b;}
      if(eq||ne)return false;
    }
    selected.push_back(q);return true;
  };
  auto global=rank(full);
  for(auto x:global){admit(x.second);if(selected.size()==12)break;}
  const auto first=selected;
  for(size_t i=0;i<std::min(size_t(3),first.size());i++)for(int sign=0;sign<2;sign++){
    std::vector<u64> mask(tw);
    for(size_t j=0;j<tw;j++)mask[j]=sign?w[first[i]]->samples[j]:~w[first[i]]->samples[j];
    size_t n=0;for(auto x:rank(mask))if(admit(x.second)&&++n==2)break;
  }
  for(auto x:global){if(selected.size()>=24)break;admit(x.second);}
  if(selected.size()>24)selected.resize(24);
  return selected;
}
static Feature prod(const std::vector<Feature*>& w,u32 a,u32 b,u32 c=900){
  if(a==b||a==c||b==c)throw std::runtime_error("duplicate factors");
  const bool cubic=c<900;
  Feature x{w[a]->at,cubic?'T':'C',a,b,{},cubic?c:0};
  x.samples.resize(residual.size());
  for(size_t j=0;j<x.samples.size();j++)x.samples[j]=w[a]->samples[j]&w[b]->samples[j]&(cubic?w[c]->samples[j]:~0ULL);
  return x;
}
static bool solve(const std::vector<Feature*>& f,u64 passes,const char* plan,const std::string& label,size_t paidcap){
  const size_t n=f.size(), tw=(passes*2/3)*W, total=passes*W, cw=(n+63)/64;
  if(tw*64<=n || residual.size()!=total)throw std::runtime_error("insufficient training lanes");
  struct Row{std::vector<u64> v,c;};
  std::vector<Row> basis;
  std::vector<int> piv(tw*64,-1);
  auto reduce=[&](std::vector<u64>& v,std::vector<u64>& c){
    for(size_t j=0;j<tw;j++)while(v[j]){
      size_t p=j*64+__builtin_ctzll(v[j]);int id=piv[p];
      if(id<0)return (int)p;
      auto& r=basis[id];for(size_t k=j;k<tw;k++)v[k]^=r.v[k];for(size_t k=0;k<cw;k++)c[k]^=r.c[k];
    }
    return -1;
  };
  std::vector<u64> v,c(cw),target(residual.begin(),residual.begin()+tw),ans(cw);
  int last=-2;
  for(size_t i=0;i<n;i++){
    if(f[i]->samples.size()!=total)throw std::runtime_error("missing cut data");
    v.assign(f[i]->samples.begin(),f[i]->samples.begin()+tw);std::fill(c.begin(),c.end(),0);c[i/64]|=1ULL<<(i%64);
    int p=reduce(v,c);
    if(p>=0){piv[p]=basis.size();basis.push_back({std::move(v),c});}
    if(i+1==n || (i+1)%128==0 || f[i]->kind!=f[i+1]->kind){
      last=reduce(target,ans);
      if(last<0){printf("FIT %s after %zu features rank %zu\n",label.c_str(),i+1,basis.size());break;}
    }
  }
  if(last>=0){printf("NO_FIT %s columns %zu rank %zu training %zu\n",label.c_str(),n,basis.size(),tw*64);fflush(stdout);return false;}
  std::vector<u64> check=residual;
  std::vector<Feature*> chosen;
  size_t paid=0;
  for(size_t i=0;i<n;i++)if((ans[i/64]>>(i%64))&1){
    chosen.push_back(f[i]);paid+=f[i]->kind=='T';
    for(size_t j=0;j<total;j++)check[j]^=f[i]->samples[j];
  }
  u64 train=0,test=0;
  for(size_t j=0;j<total;j++)(j<tw?train:test)+=pc(check[j]);
  printf("RESIDUAL %s train %llu/%zu holdout %llu/%zu selected %zu paid_terms %zu\n",label.c_str(),(unsigned long long)train,tw*64,(unsigned long long)test,(total-tw)*64,chosen.size(),paid);fflush(stdout);
  if(train||test||chosen.empty()||paid>paidcap)return false;
  std::sort(chosen.begin(),chosen.end(),[](Feature*a,Feature*b){return a->at<b->at;});
  std::ofstream out(plan);
  for(auto* x:chosen)out<<x->at<<" "<<x->kind<<" "<<x->a<<" "<<x->b<<" "<<x->c<<"\n";
  if(!out)throw std::runtime_error("plan output failed");
  return true;
}
static bool fit(u64 passes,const char* plan){
  for(size_t k=0;k<36;k++)printf("WEIGHT %zu total %llu phase_diff %llu\n",k,(unsigned long long)weight_n[k],(unsigned long long)weight_bad[k]);
  const size_t tw=(passes*2/3)*W;
  std::vector<std::vector<Feature*>> q;
  std::vector<std::vector<u32>> flags;
  for(size_t t=0;t<fs.size();t++){
    q.push_back(wires(t)); flags.push_back(rank_flags(q.back(),tw));
    printf("FLAGS %zu at %llu",t,(unsigned long long)q.back()[0]->at);
    for(auto a:flags.back())printf(" %u",a);
    puts("");
  }
  // A cofactor decomposition B(q) + g1*A1(q)+...+g4*A4(q) can use
  // every syndrome and workspace wire, not just the old workspace CZ terms.
  const size_t preferred[]={6,0,1,2,3,4,5,7,8,9,10,11};
  for(size_t t:preferred){
    std::vector<Feature> extra;
    std::set<std::pair<u32,u32>> used;
    for(auto& x:fs[t])if(x.kind=='C')used.insert(std::minmax(x.a,x.b));
    for(size_t i=0;i<std::min(size_t(4),flags[t].size());i++){
      u32 g=flags[t][i];
      for(u32 a=0;a<900;a++)if(a!=g&&used.insert(std::minmax(g,a)).second)extra.push_back(prod(q[t],g,a));
    }
    std::vector<Feature*> f;
    for(char kind:std::string("NQCHJ"))for(auto& x:fs[t])if(x.kind==kind)f.push_back(&x);
    for(auto& x:extra)f.push_back(&x);
    if(solve(f,passes,plan,"cofactor-cut-"+std::to_string(t),0))return true;
  }
  // Joint sparse cubic support, with free phase terms preceding paid CCZ terms.
  // Work-wire cross products and flag-flag products are available at all cuts.
  std::vector<std::vector<Feature>> ext(fs.size());
  for(size_t t=0;t<fs.size();t++){
    std::set<std::pair<u32,u32>> used;
    for(auto& x:fs[t])if(x.kind=='C')used.insert(std::minmax(x.a,x.b));
    auto add=[&](u32 a,u32 b){if(a!=b&&used.insert(std::minmax(a,b)).second)ext[t].push_back(prod(q[t],a,b));};
    for(size_t i=0;i<flags[t].size();i++)for(size_t j=0;j<i;j++)add(flags[t][i],flags[t][j]);
    for(size_t i=0;i<std::min(size_t(8),flags[t].size());i++)for(u32 w:workq)add(flags[t][i],w);
    size_t n=std::min(size_t(12),flags[t].size());
    for(size_t i=0;i<n;i++)for(size_t j=0;j<i;j++)for(size_t k=0;k<j;k++)ext[t].push_back(prod(q[t],flags[t][i],flags[t][j],flags[t][k]));
  }
  std::vector<Feature*> f;
  for(char kind:std::string("NQCHJT"))for(size_t t:preferred){
    for(auto& x:fs[t])if(x.kind==kind)f.push_back(&x);
    for(auto& x:ext[t])if(x.kind==kind)f.push_back(&x);
  }
  // A cubic term needs one CCZ when the original HMR coin is one.
  // Cap them at 128, preserving a large fraction of the 421 static savings.
  return solve(f,passes,plan,"joint-cofactor-cubic",128);
}

static void simulate(const Kmb& K, Run& R, u64 seed, u64 pass, const std::vector<u64>* map) {
  std::vector<u64>& q = R.q; std::vector<u64>& bits = R.b; std::vector<u64>& ph = R.ph;
  u64 top[W], cm[W]; for (int k = 0; k < W; k++) top[k] = ~0ULL;
  std::vector<std::vector<u64>> stk; std::vector<std::vector<u64>> pool;
  KDec d(K); KOp o; size_t hmr = 0; u64 tof = 0; size_t cut=0; std::deque<u32> recent;
  auto bp = [&](u32 b) { return &bits[(size_t)b * W]; };
  while (d.next(o)) {
    const u64 i = d.i - 1;
    if(map && stk.empty())while(cut<cuts.size() && i>=cuts[cut]){snapshot(cut,i,R,recent,pass);cut++;}
    if (o.base == OP_POP) {
      if (o.op & 128) { stk.emplace_back(top, top + W); const u64* b = bp(o.cond & 0x7fffffffu); const u64 inv = (o.cond >> 31) ? ~0ULL : 0; for (int k = 0; k < W; k++) top[k] &= b[k] ^ inv; }
      else if (!stk.empty()) { memcpy(top, stk.back().data(), 8 * W); stk.pop_back(); }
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
        if(map){auto it=std::find(recent.begin(),recent.end(),o.bit);if(it!=recent.end())recent.erase(it);recent.push_back(o.bit);if(recent.size()>64)recent.pop_front();}
        const u64 base = mix(seed ^ (pass * 0x2545F4914F6CDD1DULL)) + key * 0xD1B54A32D192ED03ULL;
        u64* b = bp(o.bit);
        for (int k = 0; k < W; k++) { const u64 r = (key==forced_op && forced_coin>=0) ? (forced_coin ? ~0ULL : 0ULL) : mix(base + (u64)k * 0x9E3779B97F4A7C15ULL); ph[k] ^= a[k] & r & cm[k]; a[k] &= ~cm[k]; b[k] = (b[k] & ~cm[k]) | (r & cm[k]); }
      } break;
      default: fprintf(stderr, "unknown op %u\n", o.base); exit(3);
    }
  }
  if (!stk.empty() || (map && (hmr!=map->size() || cut!=cuts.size()))) throw std::runtime_error("unbalanced scope or HMR map mismatch");
  R.tof = tof;
}

int main(int argc, char** argv) {
  if (argc != 12) { fprintf(stderr, "usage: parent child hmrmap alog weights passes seed forced_coin(-1|0|1) target_hmr\n"); return 1; }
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
  const u64 oldcut=strtoull(argv[10],nullptr,10);
  cuts={forced_op+1,forced_op+32,forced_op+128,forced_op+512,forced_op+2048,forced_op+8192,oldcut,oldcut+256,oldcut+4096,oldcut+16384,oldcut+65536,oldcut+262144};
  if(!std::is_sorted(cuts.begin(),cuts.end())||forced_coin!=1||passes<48)return 3;
  fs.resize(cuts.size());
  const int NT=1; if(passes<1 || forced_coin < -1 || forced_coin > 1 || P.nq!=900 || C.nq!=900 || P.regs!=C.regs || cdf.size()!=36) return 3;
  std::vector<u32> sq, eb;
  for (int i = 0; P.regs.count("S" + std::to_string(i)); i++) for (u32 id : P.regs["S" + std::to_string(i)]) sq.push_back(id & 0x7fffffffu);
  for (int j = 0; P.regs.count("E" + std::to_string(j)); j++) for (u32 id : P.regs["E" + std::to_string(j)]) eb.push_back(id & 0x7fffffffu);
  if(sq.size()!=840 || eb.size()!=49140) return 3;
  std::vector<u8> isS(P.nq, 0); for (u32 s : sq) isS[s] = 1;
  for(u32 q=0;q<P.nq;q++)if(!isS[q])workq.push_back(q);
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
      std::vector<u32> pos; std::vector<u8> used(4095, 0);std::array<u8,LANES> weight{};
      for (int s = 0; s < LANES; s++) {
        int k;
        if (pass % 4 == 1 || pass % 4 == 3) k = (s+pass*13) % 36;
        else if (pass % 4 == 2) k = (s+pass*7) % 18;
        else { const double u = (g.next() >> 11) * (1.0 / 9007199254740992.0); k = 0; while (k + 1 < (int)cdf.size() && u > cdf[k]) k++; }
        weight[s]=k;const int w = s >> 6; const u64 bit = 1ULL << (s & 63);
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
      auto run = [&](const Kmb& K, Run& R, const std::vector<u64>* m) {
        R.q.assign((size_t)K.nq * W, 0); R.b.assign((size_t)(K.nb + 16) * W, 0); R.ph.assign(W, 0);
        for (size_t k = 0; k < sq.size(); k++) memcpy(&R.q[(size_t)sq[k] * W], &syn[k * W], 8 * W);
        for (size_t k = 0; k < eb.size(); k++) memcpy(&R.b[(size_t)eb[k] * W], &mk[k * W], 8 * W);
        simulate(K, R, seed ^ 0xC0FFEE, pass, m);
      };
      run(P, rp, nullptr); run(C, rc, &map);
      for(int w=0;w<W;w++)residual.push_back(rp.ph[w]^rc.ph[w]);
      for(int s=0;s<LANES;s++){weight_n[weight[s]]++;weight_bad[weight[s]]+=((rp.ph[s/64]^rc.ph[s/64])>>(s%64))&1;}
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
        (unsigned long long)pass,LANES,(pass%4==1||pass%4==3)?"all_weight":pass%4==2?"low_weight":"official_distribution",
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
  if(lanes!=passes*LANES||qdiff||ediff||ctof>=ptof)return 4;
  if(!fit(passes,argv[11]))return 5;
  return 0;
}
