// An ordered list of balanced KMB sections, replayed with one native simulator.
#include "../full889/score_native256.cc"
#include <map>

struct Slice {
    size_t instructions;
    const void *columns[9];
    size_t pure_classical;
};

struct Compare {
    std::array<uint32_t, 12> left, right;
    uint32_t flag;
};

struct ClassicalSpan {
    size_t first, instructions, targets, conditions;
    std::vector<Compare> compare;
    std::vector<std::array<uint32_t, 12>> rows;
    std::vector<std::pair<uint16_t, uint16_t>> pairs;
    uint32_t flag = 0;
};

struct SeamPlan {
    const void *opcodes;
    size_t instructions;
    std::vector<ClassicalSpan> spans;
    std::vector<std::unique_ptr<SeamPlan>> additional;
};

static bool read_compare(const uint8_t *code, const uint32_t *m, const uint32_t *c,
                         uint32_t bits, Compare &out) {
    out.flag = m[0];
    if (code[0] != 0x40 || out.flag >= bits || code[37] != 0x81 || code[50] != 0x01 || c[36] != out.flag) return false;
    for (size_t bit = 0; bit < 12; ++bit) {
        const auto a = c[3 * bit], b = m[1 + 3 * bit];
        if (a >= bits || b >= bits || a == b || a == out.flag || b == out.flag) return false;
        if (code[1 + 3 * bit] != 0xc2 || code[2 + 3 * bit] != 0xc0 || code[3 + 3 * bit] != 0xc2 ||
            code[38 + bit] != 0xc2 || code[51 + bit] != 0xc2 ||
            m[2 + 3 * bit] != out.flag || m[3 + 3 * bit] != out.flag ||
            c[1 + 3 * bit] != b || c[2 + 3 * bit] != a ||
            m[37 + bit] != a || c[37 + bit] != b || m[49 + bit] != b || c[49 + bit] != a) return false;
        for (size_t prior = 0; prior < bit; ++prior) {
            if (a == out.left[prior] || a == out.right[prior] || b == out.left[prior] || b == out.right[prior]) return false;
        }
        out.left[bit] = a;
        out.right[bit] = b;
    }
    return true;
}

// The four-chart generator keeps the difference in the right word until
// the final copy. Recognize both versions of its first bit. XOR sharing
// can reorder the commuting XORs between two conditional clears.
static bool read_difference_compare(const uint8_t *code, const uint32_t *m, const uint32_t *c,
                                    uint32_t bits, size_t length, Compare &out) {
    const size_t push = length - 26;
    if (code[0] != 0x40 || code[push] != 0x81 || code[push + 13] != 0x01) return false;
    const auto flag = m[0];
    if (flag >= bits || c[push - 1] != flag) return false;
    out.flag = flag;
    for (size_t j = 0; j < 12; ++j) {
        const auto a = m[push + j], b = c[push + j];
        if (code[push + 1 + j] != 0xc2 || code[push + 14 + j] != 0xc2 ||
            m[push + 12 + j] != b || c[push + 12 + j] != a || a >= bits || b >= bits ||
            a == b || a == flag || b == flag) return false;
        for (size_t k = 0; k < j; ++k)
            if (a == out.left[k] || a == out.right[k] || b == out.left[k] || b == out.right[k]) return false;
        out.left[j] = a;
        out.right[j] = b;
    }
    size_t pos = 1;
    using Xor = std::pair<uint32_t, uint32_t>;
    const auto xor_group = [&](std::array<Xor, 3> expected, size_t n) {
        for (size_t i = 0; i < n; ++i, ++pos) {
            if (code[pos] != 0xc2) return false;
            const auto found = std::find(expected.begin(), expected.begin() + n, Xor{c[pos - 1], m[pos]});
            if (found == expected.begin() + n) return false;
            *found = Xor{UINT32_MAX, UINT32_MAX};
        }
        return true;
    };
    const auto clear_if = [&](uint32_t condition) {
        const auto i = pos++;
        return code[i] == 0xc0 && m[i] == flag && c[i - 1] == condition;
    };
    const bool compact_first = length == 74;
    if (!xor_group({Xor{out.left[0], flag}, Xor{out.left[0], out.right[0]}}, compact_first ? 1 : 2) ||
        !clear_if(out.right[0])) return false;
    for (size_t j = 1; j < 12; ++j) {
        const auto previous = compact_first && j == 1 ? out.right[0] : flag;
        if (!xor_group({Xor{out.left[j - 1], previous}, Xor{out.left[j], out.right[j]}, Xor{out.left[j], flag}}, 3) ||
            !clear_if(out.right[j])) return false;
    }
    return xor_group({Xor{out.left[11], flag}}, 1) && pos == push;
}

static void pack_comparisons(ClassicalSpan &span, uint32_t bits) {
    if (span.compare.empty()) return;
    const auto flag = span.compare.front().flag;
    std::map<std::array<uint32_t, 12>, uint16_t> by_wire;
    std::vector<std::array<uint32_t, 12>> rows;
    std::vector<std::pair<uint16_t, uint16_t>> pairs;
    std::vector<bool> occupied(bits, false);
    pairs.reserve(span.compare.size());
    constexpr size_t invalid = UINT16_MAX;
    auto assign = [&](const auto &word) -> size_t {
        const auto found = by_wire.find(word);
        if (found != by_wire.end()) return found->second;
        if (rows.size() == invalid) return invalid;
        for (auto bit : word) if (bit == flag || occupied[bit]) return invalid;
        const auto index = static_cast<uint16_t>(rows.size());
        for (auto bit : word) occupied[bit] = true;
        rows.push_back(word);
        by_wire.emplace(word, index);
        return index;
    };
    for (const auto &comp : span.compare) {
        if (comp.flag != flag) return;
        const auto left = assign(comp.left), right = assign(comp.right);
        if (left == invalid || right == invalid) return;
        pairs.emplace_back(left, right);
    }
    span.rows = std::move(rows);
    span.pairs = std::move(pairs);
    span.flag = flag;
    std::vector<Compare>{}.swap(span.compare);
}

extern "C" __declspec(dllexport) SeamPlan *prepare_seam(
    const Slice *slice, uint32_t bits, size_t target_count, size_t condition_count) try {
    if (!slice->pure_classical) throw std::runtime_error("expected pure classical chart section");
    const auto *code = static_cast<const uint8_t *>(slice->columns[0]);
    const auto *m = static_cast<const uint32_t *>(slice->columns[7]);
    const auto *c = static_cast<const uint32_t *>(slice->columns[8]);
    auto plan = std::make_unique<SeamPlan>();
    plan->opcodes = code;
    plan->instructions = slice->instructions;
    size_t pc = 0, mi = 0, ci = 0, previous = 0, mt = 0, ct = 0, hits = 0;
    while (pc < slice->instructions) {
        Compare comparator{};
        size_t length = 0;
        if (code[pc] == 0x40) {
            for (const auto width : {63u, 74u, 75u}) {
                if (pc + width > slice->instructions || mi + width - 2 > target_count ||
                    ci + width - 2 > condition_count) continue;
                if (width == 63 ? read_compare(code + pc, m + mi, c + ci, bits, comparator) :
                    read_difference_compare(code + pc, m + mi, c + ci, bits, width, comparator)) {
                    length = width;
                    break;
                }
            }
        }
        if (length) {
            if (previous != pc || plan->spans.empty())
                plan->spans.push_back({previous, pc - previous, mt, ct, {}});
            plan->spans.back().compare.push_back(comparator);
            pc += length; mi += length - 2; ci += length - 2; ++hits;
            previous = pc; mt = mi; ct = ci;
        } else {
            const auto op = code[pc++];
            mi += bool(op & 64);
            ci += bool(op & 128);
        }
    }
    if (mi != target_count || ci != condition_count || !hits) throw std::runtime_error("invalid chart plan");
    if (previous != pc) plan->spans.push_back({previous, pc - previous, mt, ct, {}});
    size_t packed = 0;
    for (auto &span : plan->spans) { pack_comparisons(span, bits); packed += span.pairs.size(); }
    std::fprintf(stderr, "Recognized %zu exact Gray compare/exchange operations; packed %zu\n", hits, packed);
    return plan.release();
} catch (const std::exception &error) {
    std::fprintf(stderr, "%s\n", error.what());
    return nullptr;
}

extern "C" __declspec(dllexport) void close_seam(SeamPlan *plan) { delete plan; }

extern "C" __declspec(dllexport) int add_seam(SeamPlan *plan, const Slice *slice, uint32_t bits,
                                                size_t target_count, size_t condition_count) {
    for (const auto &member : plan->additional)
        if (member->opcodes == slice->columns[0] && member->instructions == slice->instructions) return 1;
    std::unique_ptr<SeamPlan> entry(prepare_seam(slice, bits, target_count, condition_count));
    if (!entry) return 0;
    plan->additional.push_back(std::move(entry));
    return 1;
}

static void apply_seam(kickmix::Sim<Word, false> &sim, const Circuit &c, const SeamPlan &plan) {
    std::vector<std::array<Word, 12>> workspace;
    for (const auto &span : plan.spans) {
        if (span.instructions) {
            Circuit sub;
            sub.num_ops = span.instructions;
            sub.num_qubits = 0;
            sub.num_bits = c.num_bits;
            sub.op_types = c.op_types + span.first;
            sub.b0 = c.b0 + span.targets;
            sub.bc = c.bc + span.conditions;
            sim.apply(sub);
        }
        const Word active = sim.condition_stack.empty() ? ~Word{} : sim.condition_stack.back();
        const auto bits = sim.bit_span();
        if (!span.pairs.empty()) {
            workspace.resize(span.rows.size());
            for (size_t row = 0; row < span.rows.size(); ++row)
                for (size_t bit = 0; bit < 12; ++bit) workspace[row][bit] = bits[span.rows[row][bit]];
            Word mask{};
            for (const auto &[a, b] : span.pairs) {
                auto &left = workspace[a];
                auto &right = workspace[b];
                Word exchange{};
                std::array<Word, 12> differences;
                for (size_t bit = 0; bit < 12; ++bit) {
                    differences[bit] = left[bit] ^ right[bit];
                    exchange = (exchange & ~differences[bit]) ^ left[bit];
                }
                mask = exchange & active;
                for (size_t bit = 0; bit < 12; ++bit) {
                    const Word flip = differences[bit] & mask;
                    left[bit] ^= flip;
                    right[bit] ^= flip;
                }
            }
            bits[span.flag] = (bits[span.flag] & ~active) | mask;
            for (size_t row = 0; row < span.rows.size(); ++row)
                for (size_t bit = 0; bit < 12; ++bit) bits[span.rows[row][bit]] = workspace[row][bit];
        }
        for (const auto &compare : span.compare) {
            Word exchange{};
            std::array<Word, 12> differences;
            for (size_t bit = 0; bit < 12; ++bit) {
                const Word left = bits[compare.left[bit]];
                differences[bit] = left ^ bits[compare.right[bit]];
                exchange = (exchange & ~differences[bit]) ^ left;
            }
            const Word mask = exchange & active;
            bits[compare.flag] = (bits[compare.flag] & ~active) | mask;
            for (size_t bit = 0; bit < 12; ++bit) {
                const Word flip = differences[bit] & mask;
                bits[compare.left[bit]] ^= flip;
                bits[compare.right[bit]] ^= flip;
            }
        }
    }
}

extern "C" __declspec(dllexport) int run_slices(
    const Slice *slices, size_t num_slices, size_t qubits, size_t bits, bool scored_only, const SeamPlan *seam,
    const uint32_t *seed, size_t num_q_inputs, const uint32_t *q_ids, const uint8_t *q_inputs,
    size_t num_b_inputs, const uint32_t *b_ids, const uint8_t *b_inputs,
    uint8_t *q_outputs, uint8_t *b_outputs, uint8_t *phase, uint64_t *counts) {
    try {
        kickmix::Sim<Word, true> sim(batch_rng(seed));
        kickmix::Sim<Word, false> classical(batch_rng(seed));
        sim.ensure_big_enough_state_for(qubits, bits);
        if (scored_only) classical.ensure_big_enough_state_for(0, bits);
        write_words(sim.qubit_span(), num_q_inputs, q_ids, q_inputs);
        write_words(sim.bit_span(), num_b_inputs, b_ids, b_inputs);
        for (size_t i = 0; i < num_slices; ++i) {
            const auto &slice = slices[i];
            Circuit c;
            c.num_ops = slice.instructions;
            c.num_qubits = qubits;
            c.num_bits = bits;
            c.op_types = static_cast<kickmix::OpType *>(const_cast<void *>(slice.columns[0]));
            const auto operand = [&](size_t j) { return static_cast<uint32_t *>(const_cast<void *>(slice.columns[j])); };
            c.qqq0 = operand(1); c.qqq1 = operand(2); c.qqq2 = operand(3);
            c.qq0 = operand(4); c.qq1 = operand(5); c.q0 = operand(6);
            c.b0 = operand(7); c.bc = operand(8);
            if (scored_only && slice.pure_classical) {
                // Same KickMix interpreter, with unscored operation counters disabled.
                c.num_qubits = 0;
                const auto live = sim.bit_span();
                const auto scratch = classical.bit_span();
                std::copy(live.begin(), live.end(), scratch.begin());
                const SeamPlan *found = nullptr;
                if (seam) {
                    const auto same = [&](const SeamPlan& plan) {
                        return plan.opcodes == c.op_types && plan.instructions == c.num_ops;
                    };
                    if (same(*seam)) found = seam;
                    else for (const auto &other : seam->additional)
                        if (same(*other)) { found = other.get(); break; }
                }
                if (found) apply_seam(classical, c, *found);
                else classical.apply(c);
                std::copy(scratch.begin(), scratch.end(), live.begin());
            } else {
                sim.apply(c);
            }
        }
        for (size_t i = 0; i < qubits; ++i)
            read_word(q_outputs + bytes_per_word * i, sim.qubit_span()[i]);
        for (size_t i = 0; i < num_b_inputs; ++i)
            read_word(b_outputs + bytes_per_word * i, sim.bit_span()[b_ids[i]]);
        read_word(phase, sim.global_phase_ref());
        for (size_t op = 0; op < 256; ++op) {
            const auto &counter = sim.new_op_counters[op];
            counts[op] = 0;
            for (size_t lane = 0; lane < lanes; ++lane) counts[op] += counter.compute_total(lane);
        }
        return 0;
    } catch (const std::exception &error) {
        std::fprintf(stderr, "%s\n", error.what());
        return 1;
    }
}
