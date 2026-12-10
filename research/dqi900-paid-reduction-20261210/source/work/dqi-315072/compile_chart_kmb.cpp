// Ultra-low-RAM zero-temp-disk 9-pass streaming compacted multi-chart DQI KMB generator with IN-MEMORY Lean-proven Gray-code sort compression!
// Stores ONLY ONE Gray-converted seam array (~1.2 GB) and skips dropped sort intervals on the fly per chart!
#include "kmb.hpp"
#include "hmr_transfer.hpp"
#include "mask_paid_projection.hpp"
#include <cstdio>
#include <cstdint>
#include <vector>
#include <cstring>
#include <cstdlib>
#include <fstream>
#include <string>
#include <io.h>
#include <fcntl.h>

struct SOp { uint8_t op; uint32_t m, c; };
struct QOp { uint8_t kind; uint32_t a, b; }; // 0=CX, 1=SWAP
struct Chart {
    std::vector<std::vector<uint32_t>> e_src; // 49140
    std::vector<QOp> qops;
};
struct Range { U a, z, count; I flag, words, lo, hi; };

// Each retained key receives the same multiplicity after sorting. The rest
// of the decoder consumes the usual number of sorted slots.
static std::vector<SOp> sampled_sort(const Range& range, const std::vector<I>& bits,
                                     unsigned stride, unsigned residue) {
    std::vector<SOp> ops;
    const auto wire = [&](I index, I bit) { return bits.at(range.lo + 12*index + bit); };
    const I flag = bits.at(range.flag);
    const I n = range.words / stride;
    const auto copy_word = [&](I from, I to) {
        if (from == to) return;
        for (I bit = 0; bit < 12; ++bit) {
            ops.push_back({64, wire(to, bit), 0});
            ops.push_back({194, wire(to, bit), wire(from, bit)});
        }
    };
    const auto exchange = [&](I lhs, I rhs) {
        if (rhs >= n) return;
        ops.push_back({64, flag, 0});
        for (I bit = 0; bit < 12; ++bit) {
            const I a = wire(lhs, bit), b = wire(rhs, bit);
            ops.push_back({194, b, a});
            ops.push_back({192, flag, b});
            ops.push_back({194, flag, a});
        }
        ops.push_back({129, 0, flag});
        for (I bit = 0; bit < 12; ++bit) ops.push_back({194, wire(lhs, bit), wire(rhs, bit)});
        ops.push_back({1, 0, 0});
        for (I bit = 0; bit < 12; ++bit) ops.push_back({194, wire(rhs, bit), wire(lhs, bit)});
    };
    const auto merge = [&](auto& self, I start, I length, I step) -> void {
        if (2*step >= length) {
            exchange(start, start+step);
            return;
        }
        self(self, start, length, 2*step);
        self(self, start+step, length, 2*step);
        for (I i = start+step; i+step < start+length; i += 2*step) exchange(i, i+step);
    };
    const auto sort = [&](auto& self, I start, I length) -> void {
        if (length <= 1 || start >= n) return;
        const I half = length/2;
        self(self, start, half);
        self(self, start+half, half);
        merge(merge, start, length, 1);
    };

    for (I i = 0; i < n; ++i) copy_word(stride*i+residue, i);
    for (I i = 0; i < n; ++i)
        for (I bit = 0; bit < 11; ++bit) ops.push_back({194, wire(i, bit), wire(i, bit+1)});
    I padded = 1;
    while (padded < n) padded *= 2;
    sort(sort, 0, padded);
    for (I i = 0; i < n; ++i)
        for (I bit = 11; bit; --bit) ops.push_back({194, wire(i, bit-1), wire(i, bit)});
    for (I i = n; i-- > 0;)
        for (I j = stride; j-- > 0;) copy_word(i, stride*i+j);
    return ops;
}

static std::vector<Chart> load_charts(const char* path) {
    FILE* f = fopen(path, "rb");
    if (!f) { perror("charts_plan"); exit(2); }
    uint32_t K = 0;
    if (fread(&K, 4, 1, f) != 1) exit(2);
    std::vector<Chart> charts(K);
    for (uint32_t c = 0; c < K; ++c) {
        charts[c].e_src.resize(49140);
        for (int j = 0; j < 49140; ++j) {
            uint8_t deg = 0;
            if (fread(&deg, 1, 1, f) != 1) exit(2);
            charts[c].e_src[j].resize(deg);
            if (deg && fread(charts[c].e_src[j].data(), 4, deg, f) != deg) exit(2);
        }
        uint32_t nq = 0;
        if (fread(&nq, 4, 1, f) != 1) exit(2);
        charts[c].qops.resize(nq);
        for (uint32_t i = 0; i < nq; ++i) {
            uint8_t k = 0; uint32_t a = 0, b = 0;
            if (fread(&k, 1, 1, f) != 1 || fread(&a, 4, 1, f) != 1 || fread(&b, 4, 1, f) != 1) exit(2);
            charts[c].qops[i] = {k, a, b};
        }
    }
    fclose(f);
    return charts;
}

static std::vector<Range> load_sorts(const char* path) {
    std::ifstream in(path);
    std::string line;
    std::vector<Range> ranges;
    while (std::getline(in, line)) {
        Range r{};
        if (sscanf(line.c_str(), "SORT %llu %llu %llu flag %u words %u min %u max %u",
                   &r.a, &r.z, &r.count, &r.flag, &r.words, &r.lo, &r.hi) == 7) {
            assert(r.z - r.a == 74 * r.count && r.words == 4024 && r.hi - r.lo == 12 * (r.words - 1));
            ranges.push_back(r);
        }
    }
    assert(ranges.size() == 9);
    return ranges;
}

int main(int argc, char** argv) {
    if (argc < 8) {
        fprintf(stderr, "Usage: build_dqi_stream_gray <seam_exact.kmb> <sorts.tsv> <parent_ledger_alias.kmb> <charts_plan.bin> <n_A> <drop_mask_A_hex> <drop_mask_B_hex> [--dry]\n");
        return 1;
    }
    bool dry = false, transfer = false, rank_paid = false;
    unsigned sample_a = 1, sample_b = 1, coin_cases = 0;
    for (int i = 8; i < argc; ++i) {
        if (!strcmp(argv[i], "--dry")) dry = true;
        else if (!strcmp(argv[i], "--hmr-transfer")) transfer = true;
        else if (!strcmp(argv[i], "--mask-paid")) rank_paid = true;
        else if (!strncmp(argv[i], "--paid-traces=", 14)) {
            coin_cases = std::stoul(argv[i]+14);
            if (coin_cases < 1 || coin_cases > 2) throw std::invalid_argument("paid traces must be 1 or 2");
            rank_paid = true;
        }
        else if (!strncmp(argv[i], "--sample-a=", 11)) sample_a = std::stoul(argv[i]+11);
        else if (!strncmp(argv[i], "--sample-b=", 11)) sample_b = std::stoul(argv[i]+11);
        else throw std::invalid_argument("unknown generator option");
    }
    if (rank_paid && transfer) throw std::invalid_argument("paid predictions require the unmodified quantum body");
    if (!dry) _setmode(_fileno(stdout), _O_BINARY);

    auto ranges = load_sorts(argv[2]);
    KMB alias(argv[3]);
    const Edits aliases = transfer ? hmr_transfer(alias) : Edits{};
    auto walk_alias = [&](auto visit) {
        std::fill(std::begin(alias.off), std::end(alias.off), U{0});
        auto edit = aliases.begin();
        for (U pc = 0; pc < alias.N; ++pc) {
            const auto op = alias.next(pc);
            if (edit != aliases.end() && edit->first == pc) {
                for (const auto replacement : edit->second) visit(replacement);
                ++edit;
            } else visit(op);
        }
        alias.check();
    };
    auto charts = load_charts(argv[4]);
    uint32_t K = (uint32_t)charts.size();
    uint32_t n_A = (uint32_t)strtoul(argv[5], nullptr, 10);
    uint32_t mask_A = (uint32_t)strtoul(argv[6], nullptr, 0);
    uint32_t mask_B = (uint32_t)strtoul(argv[7], nullptr, 0);
    if ((sample_a != 1 && sample_a != 2 && sample_a != 4 && sample_a != 8) ||
        (sample_b != 1 && sample_b != 2 && sample_b != 4 && sample_b != 8))
        throw std::invalid_argument("sample stride must be 1, 2, 4 or 8");
    uint32_t always_drop = (n_A == 0) ? mask_B : ((n_A >= K) ? mask_A : (mask_A & mask_B));

    const uint32_t E_ORIG_BASE = 49140;
    const uint32_t ALIAS_BASE = 98280;
    std::vector<uint32_t> alias_map(alias.B, UINT32_MAX);
    for (I i = 0; i < 49140; ++i) alias_map[i] = i;
    uint32_t nxt_alias = ALIAS_BASE;

    U alias_regs_end = 104;
    for (U pos = 104; pos < alias.size;) {
        U t = rd(alias.p + pos), n = rd(alias.p + pos + 8);
        if (t != 0) break;
        pos += 16 + n;
        alias_regs_end = pos;
    }
    walk_alias([&](Op o) {
        if (o.raw & 64) { if (o.m >= 49140 && alias_map[o.m] == UINT32_MAX) alias_map[o.m] = nxt_alias++; }
        if (o.raw & 128) { uint32_t cb = o.c & 0x7fffffffU; if (cb >= 49140 && alias_map[cb] == UINT32_MAX) alias_map[cb] = nxt_alias++; }
    });

    std::vector<uint32_t> win_b(8292, UINT32_MAX);
    uint32_t win_used = 0;
    for (int j = 0; j < 8292; ++j) {
        win_b[j] = alias_map[1396713 + j];
        if (win_b[j] != UINT32_MAX) win_used++;
    }

    // Build ONE single Gray-converted seam array (~1.2 GB max, or smaller if always_drop != 0!)
    const uint32_t SEAM_BASE = nxt_alias;
    uint32_t nxt_seam = SEAM_BASE;
    std::vector<SOp> seam_ops;
    std::pair<U, U> gray_ranges[9];
    std::vector<uint32_t> seam_map;
    {
        KMB k(argv[1]);
        seam_map.assign(k.B, UINT32_MAX);
        for (I i = 0; i < 49140; ++i) seam_map[i] = i;
        seam_ops.reserve(100200000);
        auto push_op = [&](uint8_t raw, uint32_t m, uint32_t c) {
            uint32_t nm = 0, nc = 0;
            if (raw & 64) {
                if (m >= 49140 && seam_map[m] == UINT32_MAX) seam_map[m] = nxt_seam++;
                nm = seam_map[m];
            }
            if (raw & 128) {
                uint32_t cb = c & 0x7fffffffU;
                if (cb >= 49140 && seam_map[cb] == UINT32_MAX) seam_map[cb] = nxt_seam++;
                nc = (c & 0x80000000U) | seam_map[cb];
            }
            seam_ops.push_back({raw, nm, nc});
        };
        auto emit_cx = [&](I a, I b) { push_op(194, b, a); };
        auto emit_cif = [&](I a, I b) { push_op(192, b, a); };
        auto emit_push = [&](I a) { push_op(129, 0, a); };
        auto emit_clr = [&](I b) { push_op(64, b, 0); };

        U i = 0;
        unsigned rid = 0;
        Op v[74];
        while (i < k.N) {
            if (rid < ranges.size() && i == ranges[rid].a) {
                const auto& r = ranges[rid];
                U gs = seam_ops.size();
                bool drop_now = ((always_drop >> rid) & 1u) != 0;
                if (!drop_now) {
                    for (I a = r.lo; a <= r.hi; a += 12)
                        for (I j = 0; j < 11; ++j) emit_cx(a + j + 1, a + j);
                }
                for (U j = 0; j < r.count; ++j) {
                    for (int t = 0; t < 74; ++t) v[t] = k.next(i++);
                    I f = v[0].m, a = v[1].c, b = v[2].c;
                    assert(v[0].raw == 64 && f == r.flag && a != b && a >= r.lo && b >= r.lo && a <= r.hi && b <= r.hi);
                    if (drop_now) continue;
                    if (j + 1 == r.count) {
                        for (I t = r.lo; t <= r.hi; t += 12)
                            for (int l = 10; l >= 0; --l) emit_cx(t + l + 1, t + l);
                        for (int t = 0; t < 74; ++t) push_op((uint8_t)v[t].raw, v[t].m, v[t].c);
                        continue;
                    }
                    emit_clr(f);
                    for (int l = 0; l < 12; ++l) {
                        emit_cx(a + l, b + l);
                        emit_cif(b + l, f);
                        emit_cx(a + l, f);
                    }
                    emit_push(f);
                    for (int l = 0; l < 12; ++l) emit_cx(b + l, a + l);
                    push_op(1, 0, 0);
                    for (int l = 0; l < 12; ++l) emit_cx(a + l, b + l);
                }
                assert(i == r.z);
                gray_ranges[rid] = {gs, (U)seam_ops.size()};
                rid++;
            } else {
                Op o = k.next(i++);
                push_op((uint8_t)o.raw, o.m, o.c);
            }
        }
        k.check();
        assert(rid == 9);
        seam_ops.shrink_to_fit();
    }


    std::array<std::vector<SOp>,9> sampled_a, sampled_b;
    for (I r = 0; r < ranges.size(); ++r) {
        if (sample_a != 1 && n_A && !(mask_A >> r & 1))
            sampled_a[r] = sampled_sort(ranges[r], seam_map, sample_a, r % sample_a);
        if (sample_b != 1 && n_A < K && !(mask_B >> r & 1))
            sampled_b[r] = sampled_sort(ranges[r], seam_map, sample_b, r % sample_b);
    }

    uint32_t seam_cnt[12];
    for (int b = 0; b < 12; ++b) {
        seam_cnt[b] = seam_map[694204 + b];
        if (seam_cnt[b] == UINT32_MAX) { fprintf(stderr, "Missing seam_cnt[%d]\n", b); return 3; }
    }
    std::vector<uint32_t> seam_cache(8292);
    for (int j = 0; j < 8292; ++j) {
        seam_cache[j] = seam_map[694216 + j];
        if (win_b[j] != UINT32_MAX && seam_cache[j] == UINT32_MAX) { fprintf(stderr, "Missing seam_cache[%d]\n", j); return 3; }
    }

    const auto price = rank_paid ? mask_paid_projection(alias,coin_cases != 0) : std::vector<MaskPaidStep>{};
    const uint32_t bit_count = rank_paid ? (coin_cases == 2 ? 20 : 19) : 12;
    const uint32_t PROBE_BASE = nxt_seam;
    uint32_t next = PROBE_BASE;
    std::vector<I> probe_map(rank_paid ? alias.B : 0, UINT32_MAX);
    const auto use_probe = [&](I b) { if (probe_map.at(b) == UINT32_MAX) probe_map[b] = next++; };
    for (const auto& step : price) {
        const auto& op = step.gate;
        if (!step.charge && (op.raw & 64)) use_probe(op.m);
        if (op.cond()) use_probe(op.c & 0x7fffffff);
    }
    // Run the deterministic prefix once when the two trials have identical
    // entry state. The split is at a balanced scope boundary.
    size_t shared_price = 0, price_depth = 0;
    if (coin_cases == 2) {
        for (size_t i = 0; i < price.size() && !price[i].measurement; ++i) {
            if (price[i].gate.code() == 1) {
                if (price[i].gate.cond()) ++price_depth;
                else --price_depth;
            }
            if (!price_depth) shared_price = i+1;
        }
    }
    const uint32_t PRICE_SNAPSHOT = next;
    if (shared_price) next += PRICE_SNAPSHOT-PROBE_BASE;
    const uint32_t PRICE_COUNT = next;
    if (rank_paid) next += bit_count;
    const uint32_t CTRL_BASE = next;
    std::vector<I> best_cnt(bit_count), test_cnt(bit_count);
    for (I b = 0; b < bit_count; ++b) {
        best_cnt[b] = CTRL_BASE + b;
        test_cnt[b] = rank_paid ? PRICE_COUNT+b : seam_cnt[b];
    }
    std::vector<uint32_t> flags(K);
    for (uint32_t c = 0; c < K; ++c) flags[c] = CTRL_BASE + bit_count + c;
    const uint32_t CMP_LT = CTRL_BASE + bit_count + K;
    const uint32_t CMP_EQ = CMP_LT + 1;
    const uint32_t TMP_DIFF = CMP_EQ + 1;
    const uint32_t B_TOTAL = TMP_DIFF + 1;

    fprintf(stderr, "Layout: K=%u n_A=%u maskA=0x%x maskB=0x%x stored_seam=%zu ops B_TOTAL=%u\n",
            K, n_A, mask_A, mask_B, seam_ops.size(), B_TOTAL);
    if (B_TOTAL >= 699050) { fprintf(stderr, "B_TOTAL exceeds Kaggle limit!\n"); return 4; }

    static const size_t BUF_CAP = 1 << 20;
    std::vector<uint8_t> outbuf; outbuf.reserve(BUF_CAP + 64);
    auto flush_out = [&]() { if (!outbuf.empty()) { fwrite(outbuf.data(), 1, outbuf.size(), stdout); outbuf.clear(); } };
    auto put1 = [&](uint8_t x) { outbuf.push_back(x); if (outbuf.size() >= BUF_CAP) flush_out(); };
    auto put4 = [&](uint32_t x) { uint8_t b[4]; memcpy(b, &x, 4); outbuf.insert(outbuf.end(), b, b + 4); if (outbuf.size() >= BUF_CAP) flush_out(); };

    uint64_t col_bytes[10] = {};
    uint64_t static_paid = 0;

    auto run_pass = [&](int pass_tag) {
        auto mark_seam = [&](uint32_t chart, bool end) {
            if (pass_tag) return;
            fprintf(stderr, "seam %u %c", chart, end ? 'E' : 'B');
            for (int i = 1; i <= 9; ++i)
                fprintf(stderr, " %llu", (unsigned long long)col_bytes[i]);
            fputc('\n', stderr);
        };
        auto emit = [&](uint8_t raw, uint32_t a, uint32_t b, uint32_t t, uint32_t m, uint32_t c) {
            if (pass_tag == 0) {
                col_bytes[1] += 1;
                uint8_t ar = (raw >> 4) & 3;
                if (ar == 1) col_bytes[7] += 4;
                else if (ar == 2) { col_bytes[5] += 4; col_bytes[6] += 4; }
                else if (ar == 3) { col_bytes[2] += 4; col_bytes[3] += 4; col_bytes[4] += 4; static_paid++; }
                if (raw & 64) col_bytes[8] += 4;
                if (raw & 128) col_bytes[9] += 4;
                return;
            }
            if (pass_tag == 1) put1(raw);
            else if (pass_tag == 2 && ((raw >> 4) & 3) == 3) put4(a);
            else if (pass_tag == 3 && ((raw >> 4) & 3) == 3) put4(b);
            else if (pass_tag == 4 && ((raw >> 4) & 3) == 3) put4(t);
            else if (pass_tag == 5 && ((raw >> 4) & 3) == 2) put4(a);
            else if (pass_tag == 6 && ((raw >> 4) & 3) == 2) put4(b);
            else if (pass_tag == 7 && ((raw >> 4) & 3) == 1) put4(a);
            else if (pass_tag == 8 && (raw & 64)) put4(m);
            else if (pass_tag == 9 && (raw & 128)) put4(c);
        };
        auto clr = [&](uint32_t m) { emit(0x40, 0,0,0, m, 0); };
        auto setb = [&](uint32_t m) { emit(0x41, 0,0,0, m, 0); };
        auto set_if = [&](uint32_t m, uint32_t c) { emit(0xc1, 0,0,0, m, c); };
        auto not_if = [&](uint32_t m, uint32_t c) { emit(0xc2, 0,0,0, m, c); };
        auto push_c = [&](uint32_t c) { emit(0x81, 0,0,0, 0, c); };
        auto pop_c = [&]() { emit(0x01, 0,0,0, 0, 0); };
        auto q_cx = [&](uint32_t a, uint32_t b) { emit(0x21, a, b, 0, 0, 0); };
        auto q_swap = [&](uint32_t a, uint32_t b) { emit(0x22, a, b, 0, 0, 0); };

        auto add_price = [&](I count) {
            for (I shift = 0; shift < bit_count; ++shift) {
                if (!(count >> shift & 1)) continue;
                for (I b = shift; b+1 < bit_count; ++b) push_c(PRICE_COUNT+b);
                for (I b = bit_count; b-- > shift;) {
                    emit(66,0,0,0,PRICE_COUNT+b,0);
                    if (b != shift) pop_c();
                }
            }
        };
        auto start_mask = [&]() {
            for (I b = PROBE_BASE; b < PRICE_SNAPSHOT; ++b) clr(b);
            for (I b = 0; b < 49140; ++b)
                if (probe_map[b] != UINT32_MAX) not_if(probe_map[b],b);
            for (I b = 0; b < 8292; ++b)
                if (probe_map[1396713+b] != UINT32_MAX) not_if(probe_map[1396713+b],seam_cache[b]);
        };
        auto score_mask = [&](size_t begin, size_t end, unsigned outcome_case, I repeats) {
            for (size_t i = begin; i < end; ++i) {
                const auto& step = price[i];
                const auto& op = step.gate;
                const I condition = op.cond() ? probe_map[op.c & 0x7fffffff] | (op.c & 0x80000000u) : 0;
                if (step.charge) {
                    if (op.cond()) push_c(condition);
                    add_price(step.charge*repeats);
                    if (op.cond()) pop_c();
                } else {
                    uint8_t raw = static_cast<uint8_t>(op.raw);
                    if (step.measurement && coin_cases) {
                        U value = (step.measurement ^ 0x243f6a8885a308d3ULL) * 0x9e3779b97f4a7c15ULL;
                        value ^= value >> 29;
                        value *= 0xbf58476d1ce4e5b9ULL;
                        raw ^= ((value >> 63) ^ outcome_case) & 1;
                    }
                    emit(raw,0,0,0,(op.raw & 64) ? probe_map[op.m] : 0,condition);
                }
            }
        };

        for (uint32_t j = 0; j < 49140; ++j) not_if(E_ORIG_BASE + j, j);
        for (uint32_t c = 0; c < K; ++c) {
            if (c >= 1) for (uint32_t b = SEAM_BASE; b < PROBE_BASE; ++b) clr(b);
            for (uint32_t dst = 0; dst < 49140; ++dst) {
                clr(dst);
                for (uint32_t src : charts[c].e_src[dst]) not_if(dst, E_ORIG_BASE + src);
            }
            uint32_t cmask = (c < n_A) ? mask_A : mask_B;
            mark_seam(c, false);
            U pos = 0;
            for (int r = 0; r < 9; ++r) {
                U rs = gray_ranges[r].first, re = gray_ranges[r].second;
                for (; pos < rs; ++pos) {
                    const auto& o = seam_ops[pos];
                    emit(o.op, 0,0,0, o.m, o.c);
                }
                const auto& sampled = c < n_A ? sampled_a[r] : sampled_b[r];
                if (!sampled.empty()) {
                    for (const auto& o : sampled) emit(o.op, 0,0,0, o.m, o.c);
                    pos = re;
                } else if ((cmask >> r) & 1u) {
                    pos = re; // skip dropped sort cleanly in O(1)!
                } else {
                    for (; pos < re; ++pos) {
                        const auto& o = seam_ops[pos];
                        emit(o.op, 0,0,0, o.m, o.c);
                    }
                }
            }
            for (; pos < seam_ops.size(); ++pos) {
                const auto& o = seam_ops[pos];
                emit(o.op, 0,0,0, o.m, o.c);
            }
            mark_seam(c, true);
            if (rank_paid) {
                for (I bit = 0; bit < bit_count; ++bit) clr(PRICE_COUNT+bit);
                const I cases = std::max(1u,coin_cases);
                if (shared_price) {
                    start_mask();
                    score_mask(0,shared_price,0,cases);
                    for (I b = PROBE_BASE; b < PRICE_SNAPSHOT; ++b) {
                        const I saved = PRICE_SNAPSHOT+b-PROBE_BASE;
                        clr(saved);
                        not_if(saved,b);
                    }
                }
                for (I trial = 0; trial < cases; ++trial) {
                    if (!shared_price) start_mask();
                    else if (trial) for (I b = PROBE_BASE; b < PRICE_SNAPSHOT; ++b) {
                        clr(b);
                        not_if(b,PRICE_SNAPSHOT+b-PROBE_BASE);
                    }
                    score_mask(shared_price,price.size(),trial,1);
                }
                for (I bit = 0; bit < 12; ++bit) {
                    push_c(seam_cnt[bit]);
                    add_price((11u*cases) << bit);
                    pop_c();
                }
            }
            if (c == 0) {
                setb(flags[0]);
                for (I b = 0; b < bit_count; ++b) not_if(best_cnt[b], test_cnt[b]);
                for (int j = 0; j < 8292; ++j) if (win_b[j] != UINT32_MAX) not_if(win_b[j], seam_cache[j]);
            } else {
                clr(CMP_LT); setb(CMP_EQ);
                for (int j = bit_count-1; j >= 0; --j) {
                    clr(TMP_DIFF); not_if(TMP_DIFF, test_cnt[j]); not_if(TMP_DIFF, best_cnt[j]);
                    push_c(CMP_EQ); push_c(TMP_DIFF);
                    set_if(CMP_LT, best_cnt[j]);
                    clr(CMP_EQ);
                    pop_c(); pop_c();
                }
                push_c(CMP_LT);
                for (uint32_t p = 0; p < c; ++p) clr(flags[p]);
                setb(flags[c]);
                for (I b = 0; b < bit_count; ++b) { clr(best_cnt[b]); not_if(best_cnt[b], test_cnt[b]); }
                for (int j = 0; j < 8292; ++j) if (win_b[j] != UINT32_MAX) { clr(win_b[j]); not_if(win_b[j], seam_cache[j]); }
                pop_c();
            }
        }
        for (uint32_t dst = 0; dst < 49140; ++dst) clr(dst);
        for (uint32_t c = 0; c < K; ++c) {
            push_c(flags[c]);
            for (uint32_t dst = 0; dst < 49140; ++dst)
                for (uint32_t src : charts[c].e_src[dst]) not_if(dst, E_ORIG_BASE + src);
            pop_c();
        }
        for (uint32_t c = 0; c < K; ++c) {
            push_c(flags[c]);
            for (const auto& q : charts[c].qops) { if (q.kind == 0) q_cx(q.a, q.b); else q_swap(q.a, q.b); }
            pop_c();
        }
        walk_alias([&](Op o) {
            uint32_t nm = (o.raw & 64) ? alias_map[o.m] : 0;
            uint32_t nc = (o.raw & 128) ? ((o.c & 0x80000000U) | alias_map[o.c & 0x7fffffffU]) : 0;
            emit((uint8_t)o.raw, o.a, o.b, o.t, nm, nc);
        });
        for (uint32_t c = 0; c < K; ++c) {
            push_c(flags[c]);
            for (size_t i = charts[c].qops.size(); i-- > 0;) {
                const auto& q = charts[c].qops[i];
                if (q.kind == 0) q_cx(q.a, q.b); else q_swap(q.a, q.b);
            }
            pop_c();
        }
        for (uint32_t dst = 0; dst < 49140; ++dst) clr(dst);
        for (uint32_t j = 0; j < 49140; ++j) not_if(j, E_ORIG_BASE + j);
        if (pass_tag > 0) flush_out();
    };

    run_pass(0);
    fprintf(stderr, "Counted: ops=%llu static_paid=%llu col8=%llu col9=%llu\n",
            (unsigned long long)col_bytes[1], (unsigned long long)static_paid,
            (unsigned long long)col_bytes[8], (unsigned long long)col_bytes[9]);
    if (dry) return 0;

    uint8_t hdr[104];
    memcpy(hdr, alias.p, 104);
    memcpy(hdr + 24, &B_TOTAL, 4);
    uint64_t hdr9[9] = {col_bytes[1], col_bytes[2]/4, col_bytes[5]/4, col_bytes[7]/4, col_bytes[8]/4, col_bytes[9]/4, 0, 0, 0};
    memcpy(hdr + 32, hdr9, 72);
    fwrite(hdr, 1, 104, stdout);
    fwrite(alias.p + 104, 1, alias_regs_end - 104, stdout);
    for (int t = 1; t <= 9; ++t) {
        uint64_t tag = (uint64_t)t, ln = col_bytes[t];
        fwrite(&tag, 8, 1, stdout);
        fwrite(&ln, 8, 1, stdout);
        if (ln > 0) run_pass(t);
    }
    uint64_t t10 = 10, l10 = 0, t11 = 11, l11 = 8, z11 = 0;
    fwrite(&t10, 8, 1, stdout); fwrite(&l10, 8, 1, stdout);
    fwrite(&t11, 8, 1, stdout); fwrite(&l11, 8, 1, stdout); fwrite(&z11, 8, 1, stdout);
    fflush(stdout);
    fprintf(stderr, "Stream finished cleanly!\n");
    return 0;
}
