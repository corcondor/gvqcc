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
#include <set>

static const int W = 16, LANES = 64 * W;
static u64 forced_op=123179212; static int forced_coin=-1;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static inline u64 mix(u64 z) { z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
struct Rng { u64 s; u64 next() { s += 0x9E3779B97F4A7C15ULL; return mix(s); } u32 below(u32 n) { return (u32)(((next() >> 32) * (u64)n) >> 32); } };

struct Run { std::vector<u64> q, b, ph; u64 tof = 0; };
struct Feature { u64 at; char kind; u32 a,b; std::vector<u64> samples; };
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
    if(cut==4) for(size_t a=0;a<workq.size();a++)for(size_t b=a+1;b<workq.size();b++)add('C',workq[a],workq[b]);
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
static bool fit(u64 passes,const char* plan){
  std::vector<Feature*> f;
  const size_t order[]={4,0,1,2,3,5,6,7};
  // Free affine terms first, then quadratic/history terms. Prefer the original insertion cut.
  for(char kind:std::string("NQCHJ"))for(size_t i:order)for(auto& x:fs[i])if(x.kind==kind)f.push_back(&x);
  const size_t n=f.size(), tw=(passes*2/3)*W, total=passes*W, cw=(n+63)/64;
  if(tw*64<=n || residual.size()!=total)throw std::runtime_error("insufficient independent training lanes");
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
      if(last<0){printf("FIT after %zu features rank %zu\n",i+1,basis.size());break;}
    }
  }
  if(last>=0){printf("NO_FIT columns %zu rank %zu training %zu\n",n,basis.size(),tw*64);return false;}
  std::vector<u64> check=residual;
  std::vector<Feature*> chosen;
  for(size_t i=0;i<n;i++)if((ans[i/64]>>(i%64))&1){chosen.push_back(f[i]);for(size_t j=0;j<total;j++)check[j]^=f[i]->samples[j];}
  u64 train=0,test=0;
  for(size_t j=0;j<total;j++)(j<tw?train:test)+=__builtin_popcountll(check[j]);
  printf("RESIDUAL train %llu/%zu holdout %llu/%zu selected %zu\n",(unsigned long long)train,tw*64,(unsigned long long)test,(total-tw)*64,chosen.size());
  if(train||test||chosen.empty())return false;
  std::sort(chosen.begin(),chosen.end(),[](Feature*a,Feature*b){return a->at<b->at;});
  std::ofstream out(plan);
  for(auto* x:chosen)out<<x->at<<" "<<x->kind<<" "<<x->a<<" "<<x->b<<"\n";
  if(!out)throw std::runtime_error("plan output failed");
  return true;
}

struct HistoryProbe {
  int source_lane;
  const std::vector<u64>& omitted;
};

struct RepaymentTrace {
  std::vector<u64> target_value, legacy_parity, before, after;
};

static u64 measurement_word(u64 base, int word) {
  return mix(base + (u64)word * 0x9E3779B97F4A7C15ULL);
}

static void simulate(const Kmb& K, Run& R, u64 seed, u64 pass, const std::vector<u64>* map,
                     bool collect_features, const HistoryProbe* probe = nullptr,
                     RepaymentTrace* trace = nullptr) {
  std::vector<u64>& q = R.q; std::vector<u64>& bits = R.b; std::vector<u64>& ph = R.ph;
  u64 top[W], cm[W]; for (int k = 0; k < W; k++) top[k] = ~0ULL;
  std::vector<std::vector<u64>> stk; std::vector<std::vector<u64>> pool;
  KDec d(K); KOp o; size_t hmr = 0; u64 tof = 0; size_t cut=0; std::deque<u32> recent;
  auto bp = [&](u32 b) { return &bits[(size_t)b * W]; };
  while (d.next(o)) {
    const u64 i = d.i - 1;
    if (trace && map && i == cuts[4]) {
      trace->before = ph;
      trace->legacy_parity.assign(W, ~0ULL);
      for (u32 wire : special)
        for (int k = 0; k < W; ++k)
          trace->legacy_parity[k] ^= q[(size_t)wire * W + k];
    }
    if (trace && map && i == cuts[4] + 5)
      trace->after = ph;
    if(collect_features && stk.empty())while(cut<cuts.size() && i>=cuts[cut]){snapshot(cut,i,R,recent,pass);cut++;}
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
        if(collect_features){auto it=std::find(recent.begin(),recent.end(),o.bit);if(it!=recent.end())recent.erase(it);recent.push_back(o.bit);if(recent.size()>64)recent.pop_front();}
        const u64 base = mix(seed ^ (pass * 0x2545F4914F6CDD1DULL)) + key * 0xD1B54A32D192ED03ULL;
        const bool is_target = key == forced_op && forced_coin >= 0;
        if (trace && is_target) trace->target_value.assign(a, a + W);
        u64 coins[W];
        const size_t all_zero = probe ? 3 + probe->omitted.size() : 0;
        if (probe && !is_target) {
          const u64 source = measurement_word(base, probe->source_lane / 64);
          const u64 original = 0ULL - ((source >> (probe->source_lane % 64)) & 1ULL);
          std::fill_n(coins, W, original);
          const auto omitted = std::lower_bound(probe->omitted.begin(), probe->omitted.end(), key);
          if (omitted != probe->omitted.end() && *omitted == key) {
            const size_t flip = 1 + (omitted - probe->omitted.begin());
            const size_t zero = 1 + probe->omitted.size(), one = zero + 1;
            coins[flip / 64] ^= 1ULL << (flip % 64);
            coins[zero / 64] &= ~(1ULL << (zero % 64));
            coins[one / 64] |= 1ULL << (one % 64);
          }
          // Also test all other outcomes zero, while leaving the target forced to one.
          coins[all_zero / 64] &= ~(1ULL << (all_zero % 64));
        } else {
          for (int k = 0; k < W; k++)
            coins[k] = is_target ? (forced_coin ? ~0ULL : 0ULL) : measurement_word(base, k);
          if (probe && is_target) {
            const size_t zero_target = all_zero + 1;
            coins[zero_target / 64] &= ~(1ULL << (zero_target % 64));
          }
        }
        if (probe && !is_target) {
          const size_t zero_target = all_zero + 1;
          coins[zero_target / 64] &= ~(1ULL << (zero_target % 64));
        }
        u64* b = bp(o.bit);
        for (int k = 0; k < W; k++) { const u64 r = coins[k]; ph[k] ^= a[k] & r & cm[k]; a[k] &= ~cm[k]; b[k] = (b[k] & ~cm[k]) | (r & cm[k]); }
      } break;
      default: fprintf(stderr, "unknown op %u\n", o.base); exit(3);
    }
  }
  if (!stk.empty() || (map && hmr != map->size()) || (collect_features && cut != cuts.size()))
    throw std::runtime_error("unbalanced scope, HMR map mismatch, or missing cuts");
  R.tof = tof;
}

static std::vector<u64> omitted_history(const Kmb& parent, const std::vector<u64>& child_map) {
  std::set<u64> surviving(child_map.begin(), child_map.end());
  if (surviving.size() != child_map.size() || !surviving.count(forced_op))
    throw std::runtime_error("invalid or missing target HMR key");
  std::vector<u64> omitted;
  KDec decoder(parent);
  KOp op;
  while (decoder.next(op)) {
    if (op.base == OP_HMR && !surviving.erase(decoder.i - 1))
      omitted.push_back(decoder.i - 1);
  }
  if (!surviving.empty() || omitted.size() != 103)
    throw std::runtime_error("unexpected omitted history size or key");
  return omitted;
}

static bool lane_bit(const std::vector<u64>& words, int lane, size_t item = 0) {
  return (words[item * W + lane / 64] >> (lane % 64)) & 1;
}

static void history_witness(const Kmb& parent, const Kmb& child, const Run& original_parent,
                            const Run& original_child, const std::vector<u64>& child_map,
                            const std::vector<u64>& omitted, const std::vector<u32>& sq,
                            const std::vector<u32>& eb, const std::vector<u64>& syn,
                            const std::vector<u64>& masks, u64 seed, u64 pass, int lane) {
  const HistoryProbe probe{lane, omitted};
  const size_t zero = omitted.size() + 1, one = zero + 1, all_zero = one + 1;
  RepaymentTrace parent_trace, child_trace;
  auto replay = [&](const Kmb& circuit, const std::vector<u64>* map, RepaymentTrace& trace) {
    Run run;
    run.q.resize((size_t)circuit.nq * W);
    run.b.resize((size_t)(circuit.nb + 16) * W);
    run.ph.resize(W);
    for (size_t i = 0; i < sq.size(); ++i)
      std::fill_n(&run.q[(size_t)sq[i] * W], W, 0ULL - (u64)lane_bit(syn, lane, i));
    for (size_t i = 0; i < eb.size(); ++i)
      std::fill_n(&run.b[(size_t)eb[i] * W], W, 0ULL - (u64)lane_bit(masks, lane, i));
    simulate(circuit, run, seed ^ 0xC0FFEE, pass, map, false, &probe, &trace);
    return run;
  };
  const Run a = replay(parent, nullptr, parent_trace);
  const Run b = replay(child, &child_map, child_trace);
  auto check_baseline = [&](const Run& run, const Run& original) {
    if (lane_bit(run.ph, 0) != lane_bit(original.ph, lane))
      throw std::runtime_error("witness replay phase differs");
    for (u32 q = 0; q < parent.nq; ++q)
      if (lane_bit(run.q, 0, q) != lane_bit(original.q, lane, q))
        throw std::runtime_error("witness replay quantum value differs");
    for (u32 bit : eb)
      if (lane_bit(run.b, 0, bit) != lane_bit(original.b, lane, bit))
        throw std::runtime_error("witness replay external classical value differs");
  };
  check_baseline(a, original_parent);
  check_baseline(b, original_child);
  // Every child instruction sees identical inputs and coins in lanes 0..one.
  for (size_t i = 1; i <= one; ++i)
    if (lane_bit(b.ph, i) != lane_bit(b.ph, 0))
      throw std::runtime_error("hidden parent key affected child phase");
  printf("WITNESS seed %" PRIu64 " batch %" PRIu64 " lane %d parent_phase %d child_phase %d omitted %zu\n",
         seed, pass, lane, lane_bit(a.ph, 0), lane_bit(b.ph, 0), omitted.size());
  auto equal_values = [&](size_t variant) {
    return std::all_of(sq.begin(), sq.end(), [&](u32 q) {
             return lane_bit(a.q, variant, q) == lane_bit(a.q, 0, q);
           }) &&
           std::all_of(workq.begin(), workq.end(), [&](u32 q) {
             return lane_bit(a.q, variant, q) == lane_bit(a.q, 0, q);
           }) &&
           std::all_of(eb.begin(), eb.end(), [&](u32 bit) {
             return lane_bit(a.b, variant, bit) == lane_bit(a.b, 0, bit);
           });
  };
  size_t single = 0;
  const u64 coin_seed = mix((seed ^ 0xC0FFEE) ^ (pass * 0x2545F4914F6CDD1DULL));
  for (size_t i = 0; i < omitted.size(); ++i) {
    if (lane_bit(a.ph, i + 1) == lane_bit(a.ph, 0)) continue;
    const u64 base = coin_seed + omitted[i] * 0xD1B54A32D192ED03ULL;
    const bool from = (measurement_word(base, lane / 64) >> (lane % 64)) & 1ULL;
    ++single;
    printf("HIDDEN_SINGLE parent_op %" PRIu64 " from %d to %d parent_phase %d child_phase %d parent_values_match %d\n",
           omitted[i], from, !from, lane_bit(a.ph, i + 1), lane_bit(b.ph, i + 1),
           equal_values(i + 1));
  }
  printf("HIDDEN_GROUP parent_all_omitted_zero %d parent_all_omitted_one %d "
         "all_other_zero_parent %d all_other_zero_child %d sensitive_single %zu obstructed %d\n",
         lane_bit(a.ph, zero), lane_bit(a.ph, one), lane_bit(a.ph, all_zero), lane_bit(b.ph, all_zero),
         single, single != 0 || lane_bit(a.ph, zero) != lane_bit(a.ph, 0) ||
                              lane_bit(a.ph, one) != lane_bit(a.ph, 0));
  if (parent_trace.target_value.size() != W || child_trace.target_value.size() != W ||
      child_trace.legacy_parity.size() != W || child_trace.before.size() != W ||
      child_trace.after.size() != W)
    throw std::runtime_error("repayment trace is missing");
  const size_t variants[] = {0, all_zero, all_zero + 1};
  const char* const labels[] = {"recorded", "others_zero", "all_zero"};
  for (size_t j = 0; j < 3; ++j) {
    const size_t v = variants[j];
    const bool measured = lane_bit(parent_trace.target_value, v);
    const bool parity = lane_bit(child_trace.legacy_parity, v);
    const bool emitted = lane_bit(child_trace.before, v) ^ lane_bit(child_trace.after, v);
    const bool raw_diff = lane_bit(a.ph, v) ^ lane_bit(b.ph, v);
    if (lane_bit(child_trace.target_value, v) != measured || emitted != (j < 2 && parity))
      throw std::runtime_error("target measurement or correction window changed");
    printf("REPAYMENT batch %" PRIu64 " history %s target_coin %d measured_wire %d "
           "legacy_parity %d applied_phase %d required_phase %d raw_diff %d\n",
           pass, labels[j], j < 2, measured, parity, emitted, raw_diff ^ emitted, raw_diff);
  }
}

int main(int argc, char** argv) {
  if (argc != 12) { fprintf(stderr, "usage: parent child hmrmap alog weights passes seed forced_coin target_hmr child_cut plan_or_--hidden-history\n"); return 1; }
  const bool hidden_history = std::string(argv[11]) == "--hidden-history";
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
  cuts={forced_op+1,forced_op+256,forced_op+2048,forced_op+8192,oldcut,oldcut+4096,oldcut+16384,oldcut+65536};
  if(!std::is_sorted(cuts.begin(),cuts.end())||forced_coin!=1||passes<(hidden_history?1:24))return 3;
  fs.resize(cuts.size());
  const auto omitted = hidden_history ? omitted_history(P, map) : std::vector<u64>{};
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
      std::vector<u32> pos; std::vector<u8> used(4095, 0);
      for (int s = 0; s < LANES; s++) {
        int k;
        if (pass % 4 == 1) k = s % 36;  // all weights including 0..17
        else if (pass % 4 == 2) k = 35;
        else { const double u = (g.next() >> 11) * (1.0 / 9007199254740992.0); k = 0; while (k + 1 < (int)cdf.size() && u > cdf[k]) k++; }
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
      auto run = [&](const Kmb& K, Run& R, const std::vector<u64>* m) {
        R.q.assign((size_t)K.nq * W, 0); R.b.assign((size_t)(K.nb + 16) * W, 0); R.ph.assign(W, 0);
        for (size_t k = 0; k < sq.size(); k++) memcpy(&R.q[(size_t)sq[k] * W], &syn[k * W], 8 * W);
        for (size_t k = 0; k < eb.size(); k++) memcpy(&R.b[(size_t)eb[k] * W], &mk[k * W], 8 * W);
        simulate(K, R, seed ^ 0xC0FFEE, pass, m, m && !hidden_history);
      };
      run(P, rp, nullptr); run(C, rc, &map);
      if (hidden_history) {
        if (pass == 1 || pass == 7) {
          int lane = -1;
          for (int w = 0; w < W && lane < 0; ++w)
            if (const u64 mismatches = rp.ph[w] ^ rc.ph[w])
              lane = w * 64 + __builtin_ctzll(mismatches);
          if (lane < 0) throw std::runtime_error("expected pinned phase witness missing");
          history_witness(P, C, rp, rc, map, omitted, sq, eb, syn, mk, seed, pass, lane);
        }
      } else {
        for(int w=0;w<W;w++)residual.push_back(rp.ph[w]^rc.ph[w]);
      }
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
  if(lanes!=passes*LANES||qdiff||ediff||ctof>=ptof)return 4;
  if(!hidden_history && !fit(passes,argv[11]))return 5;
  return 0;
}
