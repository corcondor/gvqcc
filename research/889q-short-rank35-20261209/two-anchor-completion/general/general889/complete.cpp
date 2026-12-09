// SPDX-License-Identifier: Apache-2.0
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

using Word = std::uint16_t;
using Poly = std::vector<Word>;
constexpr int order = 4095;
constexpr int moments = 70;
constexpr int radius = 35;

struct Field {
    std::array<Word, 2 * order> exp{};
    std::array<int, order + 1> log{};
    std::array<Word,order+1> traces{}, trace_dual{};
    mutable std::uint64_t multiplications = 0, inversions = 0;

    Field() {
        int x = 1;
        for (int i = 0; i < order; ++i) {
            exp[i] = exp[i + order] = x;
            log[x] = i;
            x <<= 1;
            if (x & 4096) x ^= 0x1053;
        }
        for (int x = 1; x <= order; ++x) {
            Word coords = 0;
            for (int j = 0; j < 12; ++j) {
                int exponent = log[x] + log[1 << j];
                Word trace = 0;
                for (int k = 0; k < 12; ++k) {
                    trace ^= exp[exponent % order];
                    exponent = (2*exponent) % order;
                }
                if (trace > 1) throw std::logic_error("not a binary trace");
                coords |= trace << j;
            }
            traces[x] = coords;
            trace_dual[coords] = x;
        }
    }

    Word mul(Word a, Word b) const {
        ++multiplications;
        return a && b ? exp[log[a] + log[b]] : 0;
    }

    Word inv(Word a) const {
        if (!a) throw std::runtime_error("zero pivot");
        ++inversions;
        return exp[order - log[a]];
    }
} gf;

Word coefficient(const Poly &q, const Poly &sequence, int index) {
    Word result = 0;
    const int first = std::max(0, index + 1 - static_cast<int>(sequence.size()));
    const int end = std::min(index + 1, static_cast<int>(q.size()));
    for (int k = first; k < end; ++k)
        result ^= gf.mul(q[k], sequence[index - k]);
    return result;
}

void add_scaled(Poly &target, const Poly &source, Word scale, int shift = 0) {
    if (!scale || source.empty()) return;
    target.resize(std::max(target.size(), source.size() + shift));
    for (size_t i = 0; i < source.size(); ++i)
        target[i + shift] ^= gf.mul(source[i], scale);
    while (!target.empty() && !target.back()) target.pop_back();
}

struct PadeRow {
    Poly q;
    int shifted_degree;
    std::array<Word, 2> endpoint{};
};

struct BerlekampMassey {
    Poly q{1}, backup{1};
    int degree = 0, lag = 1;
    Word inverse_discrepancy = 1;

    void add_moment(const Poly &sequence, int n) {
        const Word discrepancy = coefficient(q, sequence, n);
        if (!discrepancy) { ++lag; return; }
        const bool advance = 2 * degree <= n;
        Poly before;
        if (advance) before = q;
        add_scaled(q, backup, gf.mul(discrepancy, inverse_discrepancy), lag);
        if (advance) {
            degree = n + 1 - degree;
            backup = std::move(before);
            inverse_discrepancy = gf.inv(discrepancy);
            lag = 1;
        } else {
            ++lag;
        }
    }
};

BerlekampMassey berlekamp_massey(const Poly &sequence) {
    BerlekampMassey state;
    for (int n = 0; n < static_cast<int>(sequence.size()); ++n) state.add_moment(sequence, n);
    return state;
}

using Endpoints = std::array<Word, 2>;

// Keep the normalised Berlekamp-Massey row and the row before the last
// degree increase. The latter is shifted to expose its saved discrepancy
// at the current moment. Its numerator need not be materialised.
std::array<PadeRow, 2> projected_basis(const Poly &projected, const Endpoints &anchor,
                                      const Endpoints &initial) {
    PadeRow active{{1}, 0, initial};
    PadeRow backup{{}, 1, {gf.mul(anchor[0], anchor[0]), gf.mul(anchor[1], anchor[1])}};
    int backup_index = 0;
    Word inverse_backup_discrepancy = 1;
    for (int i = 0; i < static_cast<int>(projected.size()); ++i) {
        const Word fresh = coefficient(active.q, projected, i);
        if (fresh) {
            const bool advance = 2 * active.shifted_degree <= i;
            PadeRow previous;
            if (advance) previous = active;
            const Word scale = gf.mul(fresh, inverse_backup_discrepancy);
            if (!backup.q.empty()) add_scaled(active.q, backup.q, scale, i - backup_index);
            for (std::size_t k = 0; k < anchor.size(); ++k)
                active.endpoint[k] ^= gf.mul(scale, backup.endpoint[k]);
            if (advance) {
                active.shifted_degree = i + 1 - active.shifted_degree;
                backup = std::move(previous);
                backup_index = i;
                inverse_backup_discrepancy = gf.inv(fresh);
            }
        }
        for (std::size_t k = 0; k < anchor.size(); ++k)
            backup.endpoint[k] = gf.mul(anchor[k], backup.endpoint[k]);
    }
    const int final_shift = static_cast<int>(projected.size()) - backup_index;
    if (!backup.q.empty()) backup.q.insert(backup.q.begin(), final_shift, 0);
    backup.shifted_degree += final_shift;
    return {std::move(active), std::move(backup)};
}

using Boundary = std::array<Word, 9>;  // a,b,c,d,r,s,det,x,y

struct Completion {
    Poly locator;
    Boundary boundary{};
    bool used_two_by_two = false;
    int projected_minimum = 0;
    bool attached_anchors = false;
};

struct Column {
    const Poly *q;
    int shift;
    Word constant, first, second;
};

// Reduce the constant-coefficient equation first. Full-rank degree 35 then
// has exactly two directions. Keep the general 2-row elimination for rank
// deficiency and test it even when an anchor lies in the true support.
Completion finish(const Endpoints &anchor, const std::array<PadeRow, 2> &rows, int d) {
    std::vector<Column> columns;
    for (const auto &row : rows) {
        if (row.q.empty()) continue;
        auto values = row.endpoint;
        for (int shift = 0; shift <= d - row.shifted_degree; ++shift) {
            columns.push_back({&row.q, shift, shift ? Word{0} : row.q.front(), values[0], values[1]});
            for (unsigned k = 0; k < 2; ++k) values[k] = gf.mul(values[k],anchor[k]);
        }
    }
    const auto pivot = std::find_if(columns.begin(), columns.end(), [](const Column &col) { return col.constant; });
    if (pivot == columns.end()) return {};
    std::iter_swap(columns.begin(), pivot);
    const Column &base = columns.front();
    // The row shifted by the last step has zero constant coefficient.
    const Word unit = base.constant == 1 ? 1 : gf.inv(base.constant);
    const Word first = gf.mul(base.first,unit);
    const Word second = gf.mul(base.second,unit);
    std::vector<std::array<Word, 2>> directions;
    for (auto it = columns.begin() + 1; it != columns.end(); ++it) {
        if (it->constant) throw std::logic_error("more than one unshifted denominator");
        directions.push_back({it->first, it->second});
    }

    Completion answer;
    std::vector<Word> coordinates(directions.size());
    const auto first_nonzero = std::find_if(directions.begin(), directions.end(),
                                          [](auto col) { return col[0] || col[1]; });
    if (first_nonzero == directions.end()) {
        if (first || second) return {};
    } else {
        const size_t i = first_nonzero - directions.begin();
        const auto [a, c] = *first_nonzero;
        const auto independent = std::find_if(first_nonzero + 1, directions.end(), [&](auto col) {
            return gf.mul(a, col[1]) != gf.mul(col[0], c);
        });
        if (independent == directions.end()) {
            if (gf.mul(a, second) != gf.mul(c, first)) return {};
            coordinates[i] = a ? gf.mul(first, gf.inv(a)) : gf.mul(second, gf.inv(c));
        } else {
            const size_t j = independent - directions.begin();
            const auto [b, e] = *independent;
            const Word det = gf.mul(a, e) ^ gf.mul(b, c);
            const Word inv_det = gf.inv(det);
            coordinates[i] = gf.mul(gf.mul(e, first) ^ gf.mul(b, second), inv_det);
            coordinates[j] = gf.mul(gf.mul(c, first) ^ gf.mul(a, second), inv_det);
            answer.used_two_by_two = true;
            answer.boundary = {a, b, c, e, first, second, det, coordinates[i], coordinates[j]};
        }
    }

    add_scaled(answer.locator, *base.q, unit);
    for (size_t i = 0; i < coordinates.size(); ++i) {
        const auto &col = columns[i + 1];
        add_scaled(answer.locator, *col.q, coordinates[i], col.shift);
    }
    if (answer.locator.empty() || answer.locator[0] != 1 || answer.locator.size() > static_cast<size_t>(d + 1))
        throw std::logic_error("invalid completion");
    return answer;
}

Completion complete(const Poly &raw, Word a, Word b) {
    const Word sum = a ^ b, product = gf.mul(a, b);
    const Endpoints anchor{gf.inv(a), gf.inv(b)};
    const Word linear = raw[1] ^ gf.mul(sum,raw[0]);
    const Endpoints initial{static_cast<Word>(raw[0] ^ gf.mul(anchor[0],linear)),
                            static_cast<Word>(raw[0] ^ gf.mul(anchor[1],linear))};
    Poly projected(moments - 2);
    for (int i = 0; i < moments - 2; ++i)
        projected[i] = raw[i + 2] ^ gf.mul(sum, raw[i + 1]) ^ gf.mul(product, raw[i]);
    const auto rows = projected_basis(projected, anchor, initial);
    const int minimum = std::min(rows[0].shifted_degree, rows[1].shifted_degree);
    // Each linear factor annihilates one boundary evaluation. If their
    // product fits the degree bound, the resulting row already satisfies all
    // 70 original moments and we can skip solving the boundary system.
    const auto &normalised = rows[0];
    const auto &[at_a, at_b] = normalised.endpoint;
    if (normalised.shifted_degree + (at_a != 0) + (at_b != 0) <= radius) {
        Poly locator = normalised.q;
        if (at_a) add_scaled(locator, normalised.q, a, 1);
        if (at_b) {
            const auto partial = locator;
            add_scaled(locator, partial, b, 1);
        }
        // With at most 35 true positions, any annihilator of degree at most
        // 35 contains the complete support. On a legal input, the projected
        // minimum is the projected support size whenever it is at most 34.
        return {std::move(locator), {}, false, minimum, at_a || at_b};
    }
    for (int d = minimum; d <= radius; ++d) {
        Completion result = finish(anchor, rows, d);
        if (result.locator.empty()) continue;
        result.projected_minimum = minimum;
        return result;
    }
    throw std::runtime_error("no normalised locator of degree at most 35");
}

Word evaluate(const Poly &p, Word x) {
    Word y = 0;
    for (auto it = p.rbegin(); it != p.rend(); ++it) y = gf.mul(y, x) ^ *it;
    return y;
}

void make_monic(Poly &p) {
    if (p.back() == 1) return;
    const Word inverse = gf.inv(p.back());
    for (auto &value : p) value = gf.mul(value, inverse);
}

// The divisor is monic. When a quotient is requested, it is defined even
// for a zero remainder and nontrivial highest-degree cancellation.
Poly remainder(Poly dividend, const Poly &divisor, Poly *quotient = nullptr) {
    if (dividend.size() < divisor.size()) {
        if (quotient) quotient->clear();
        return dividend;
    }
    if (quotient) quotient->assign(dividend.size() - divisor.size() + 1, 0);
    while (dividend.size() >= divisor.size()) {
        const std::size_t offset = dividend.size() - divisor.size();
        const Word lead = dividend.back();
        if (quotient) (*quotient)[offset] = lead;
        dividend.pop_back();
        for (std::size_t j = 0; j + 1 < divisor.size(); ++j)
            if (lead && divisor[j]) dividend[offset + j] ^= gf.mul(lead, divisor[j]);
        while (!dividend.empty() && !dividend.back()) dividend.pop_back();
    }
    return dividend;
}

Poly gcd(Poly first, Poly second) {
    while (!second.empty()) {
        make_monic(second);
        auto next = remainder(std::move(first), second);
        first = std::move(second);
        second = std::move(next);
    }
    return first;
}

// Sample a full binary basis. The trace pairing is nondegenerate, so all
// twelve tests distinguish every pair of field elements for every seed.
std::array<Word, 12> trace_basis() {
    std::mt19937 rng(0x343568);
    std::array<Word, 12> basis{}, echelon{};
    for (Word &chosen : basis) {
        while (!chosen) {
            const Word candidate = static_cast<Word>(rng() & 4095);
            Word remaining = candidate;
            for (unsigned bit = 0; bit < 12 && remaining; ++bit) {
                if (!(remaining & (1u << bit))) continue;
                if (!echelon[bit]) {
                    echelon[bit] = remaining;
                    chosen = candidate;
                    break;
                }
                remaining ^= echelon[bit];
            }
        }
    }
    return basis;
}

void trace_split(const Poly &factor, const std::array<Word, 12> &basis, std::size_t first,
                 std::vector<Word> &roots) {
    if (factor.size() == 2) {
        roots.push_back(factor.front());
        return;
    }
    std::array<Poly, 12> powers{Poly{0, 1}};
    for (std::size_t i = 1; i < powers.size(); ++i) {
        const auto &previous = powers[i - 1];
        if (previous.empty()) break;
        Poly squared(2 * previous.size() - 1);
        for (std::size_t j = 0; j < previous.size(); ++j)
            squared[2*j] = gf.mul(previous[j], previous[j]);
        powers[i] = remainder(std::move(squared), factor);
    }
    for (std::size_t i = first; i < basis.size(); ++i) {
        Poly trace;
        Word scalar = basis[i];
        for (const auto &power : powers) {
            add_scaled(trace, power, scalar);
            scalar = gf.mul(scalar, scalar);
        }
        const Poly part = gcd(factor, std::move(trace));
        if (part.size() == 1 || part.size() == factor.size()) continue;
        Poly complement;
        if (!remainder(factor, part, &complement).empty())
            throw std::logic_error("trace factor failed exact division");
        trace_split(part, basis, i + 1, roots);
        trace_split(complement, basis, i + 1, roots);
        return;
    }
    throw std::logic_error("locator did not split into distinct field roots");
}

std::vector<Word> locate_roots(Poly locator, bool factor) {
    std::vector<Word> roots;
    if (locator.size() <= 1) return roots;
    if (factor) {
        static const auto basis = trace_basis();
        make_monic(locator);
        trace_split(locator, basis, 0, roots);
        std::sort(roots.begin(), roots.end());
        if (roots.empty() || !roots.front() || std::adjacent_find(roots.begin(), roots.end()) != roots.end() ||
            std::any_of(roots.begin(), roots.end(), [&](Word point) { return evaluate(locator, point); }))
            throw std::logic_error("factor roots failed locator verification");
    } else {
        for (int j = 0; j < order; ++j) {
            const Word point = gf.exp[order-j];
            if (!evaluate(locator, point)) roots.push_back(point);
        }
    }
    if (roots.size() + 1 != locator.size()) throw std::logic_error("locator root count");
    return roots;
}

// Forney evaluation is used only when the replay record includes a mask.
bool phase(const Poly &raw, const Poly &q, const std::array<Word, order> &mask) {
    const int d = static_cast<int>(q.size()) - 1;
    if (!d) return false;
    Poly n(d), derivative(d);
    for (int i = 0; i < d; ++i) n[i] = coefficient(q, raw, i);
    for (int i = 1; i <= d; i += 2) derivative[i - 1] = q[i];
    bool sign = false;
    int roots = 0;
    std::array<Word, moments> rebuilt{};
    for (int i = 0; i < order; ++i) {
        const Word inverse_root = gf.exp[order - i];
        if (evaluate(q, inverse_root)) continue;
        const Word magnitude = gf.mul(evaluate(n, inverse_root), gf.inv(evaluate(derivative, inverse_root)));
        if (!magnitude) throw std::logic_error("zero amplitude");
        sign ^= __builtin_parity(static_cast<unsigned>(magnitude & mask[i]));
        ++roots;
        const Word root = gf.exp[i];
        Word term = magnitude;
        for (auto &value : rebuilt) { term = gf.mul(term, root); value ^= term; }
    }
    if (roots != d || !std::equal(raw.begin(), raw.end(), rebuilt.begin()))
        throw std::logic_error("held-out reconstruction failed");
    return sign;
}

bool projected_phase(const Poly &raw, const Poly &q, const std::array<Word,order> &mask,
                     int a, int b, bool factor) {
    const Word u = gf.exp[a], v = gf.exp[b], uv = gf.mul(u,v), sum = u ^ v;
    Poly projected(68);
    for (int i = 0; i < 68; ++i)
        projected[i] = raw[i+2] ^ gf.mul(sum,raw[i+1]) ^ gf.mul(uv,raw[i]);
    const Word wanted_a = gf.mul(gf.trace_dual[mask[a]],gf.inv(u));
    const Word wanted_b = gf.mul(gf.trace_dual[mask[b]],gf.inv(v));
    const Word linear = gf.mul(wanted_a ^ wanted_b,gf.inv(sum));
    const Word constant = wanted_a ^ gf.mul(linear,u);
    bool answer = __builtin_parity(static_cast<unsigned>((gf.traces[constant]&raw[0]) ^ (gf.traces[linear]&raw[1])));
    const int d = static_cast<int>(q.size())-1;
    Poly n(d), derivative(d);
    for (int i = 0; i < d; ++i) n[i] = coefficient(q,projected,i);
    for (int i = 1; i <= d; i += 2) derivative[i-1] = q[i];
    Poly rebuild(68);
    for (const Word point : locate_roots(q, factor)) {
        const int j = (order - gf.log[point]) % order;
        const Word x = gf.exp[j], value = evaluate(n,point);
        if (j == a || j == b) {
            if (value) throw std::logic_error("projected numerator did not cancel the anchor");
            continue;
        }
        const Word magnitude = gf.mul(value,gf.inv(evaluate(derivative,point)));
        const Word f = gf.mul(x^u,x^v);
        const Word dual = gf.mul(gf.trace_dual[mask[j]] ^ gf.mul(x,constant ^ gf.mul(x,linear)),gf.inv(f));
        answer ^= __builtin_parity(static_cast<unsigned>(magnitude & gf.traces[dual]));
        Word term = magnitude;
        for (auto &moment : rebuild) { term = gf.mul(term,x); moment ^= term; }
    }
    if (rebuild != projected) throw std::logic_error("projected reconstruction failed");
    return answer;
}

int main(int argc, char **argv) try {
    if (argc != 5 && argc != 6) {
        std::cerr << "usage: complete (INPUT.bin|-) BOUNDARIES.bin ANCHOR_INDEX_A ANCHOR_INDEX_B [--with-phase|--with-projected-phase|--with-factored-phase]\n";
        return 2;
    }
    const int a = std::stoi(argv[3]), b = std::stoi(argv[4]);
    if (a < 0 || a >= order || b < 0 || b >= order || a == b)
        throw std::runtime_error("anchors must be distinct indexes in [0,4095)");
    const bool with_phase = argc == 6;
    const bool use_factor = with_phase && std::string(argv[5]) == "--with-factored-phase";
    const bool use_projection = use_factor || (with_phase && std::string(argv[5]) == "--with-projected-phase");
    if (with_phase && !use_projection && std::string(argv[5]) != "--with-phase")
        throw std::runtime_error("unknown option");
    const bool from_stdin = std::string(argv[1]) == "-";
    std::ifstream file;
    if (!from_stdin) file.open(argv[1], std::ios::binary);
#ifdef _WIN32
    if (from_stdin && _setmode(_fileno(stdin), _O_BINARY) < 0)
        throw std::runtime_error("cannot read binary data on stdin");
#endif
    std::ios::sync_with_stdio(false);
    std::istream &input = from_stdin ? std::cin : file;
    std::ofstream output(argv[2], std::ios::binary);
    if (!input || !output) throw std::runtime_error("input or output unavailable");
    Poly raw(moments);
    std::array<Word, order> mask{};
    std::array<int, radius + 1> weights{};
    int samples = 0, two_by_two = 0, errors = 0, completion_34_to_35 = 0, attached_anchors = 0;
    std::uint64_t completion_muls = 0, completion_invs = 0, reference_muls = 0, reference_invs = 0;
    std::uint64_t phase_muls = 0, phase_invs = 0;
    while (input.read(reinterpret_cast<char *>(raw.data()), moments * sizeof(Word))) {
        if (std::any_of(raw.begin(), raw.end(), [](Word x) { return x > order; }))
            throw std::runtime_error("invalid syndrome word");
        gf.multiplications = gf.inversions = 0;
        const auto solved = complete(raw, gf.exp[a], gf.exp[b]);
        completion_muls += gf.multiplications;
        completion_invs += gf.inversions;
        gf.multiplications = gf.inversions = 0;
        if (solved.locator != berlekamp_massey(raw).q) throw std::logic_error("raw BM locator disagrees");
        reference_muls += gf.multiplications;
        reference_invs += gf.inversions;
        for (int n = static_cast<int>(solved.locator.size()) - 1; n < moments; ++n)
            if (coefficient(solved.locator, raw, n)) throw std::logic_error("raw residual failed");
        weights.at(solved.locator.size() - 1)++;
        completion_34_to_35 += solved.projected_minimum == 34 && solved.locator.size() == 36;
        ++samples;
        two_by_two += solved.used_two_by_two;
        attached_anchors += solved.attached_anchors;
        output.write(reinterpret_cast<const char *>(solved.boundary.data()), sizeof(Boundary));
        if (with_phase) {
            if (!input.read(reinterpret_cast<char *>(mask.data()), sizeof(mask))) throw std::runtime_error("truncated mask");
            if (std::any_of(mask.begin(), mask.end(), [](Word x) { return x > order; })) throw std::runtime_error("invalid mask");
            const int expected = input.get();
            if (expected != 0 && expected != 1) throw std::runtime_error("missing phase label");
            gf.multiplications = gf.inversions = 0;
            const bool actual = use_projection ? projected_phase(raw,solved.locator,mask,a,b,use_factor)
                                               : phase(raw,solved.locator,mask);
            phase_muls += gf.multiplications;
            phase_invs += gf.inversions;
            errors += actual != expected;
        }
    }
    if (!input.eof() || input.gcount()) throw std::runtime_error("truncated syndrome");
    if (!output || !samples) throw std::runtime_error("incomplete run");
    std::cout << "{\"shots\":" << samples << ",\"raw_locator_disagreements\":0,\"two_by_two\":" << two_by_two
              << ",\"completion_34_to_35\":" << completion_34_to_35
              << ",\"attached_anchors\":" << attached_anchors
              << ",\"phase_checked\":" << (with_phase ? samples : 0) << ",\"phase_errors\":" << errors
              << ",\"phase_from_projected_moments\":" << (use_projection ? "true" : "false")
              << ",\"factored_roots\":" << (use_factor ? "true" : "false")
              << ",\"phase_muls\":" << phase_muls << ",\"phase_invs\":" << phase_invs
              << ",\"completion_muls\":" << completion_muls << ",\"completion_invs\":" << completion_invs
              << ",\"projection_constant_muls\":" << static_cast<std::uint64_t>(samples) * (1 + 2 * (moments - 2))
              << ",\"reference_muls\":" << reference_muls << ",\"reference_invs\":" << reference_invs
              << ",\"weights\":[";
    for (int i = 0; i <= radius; ++i) std::cout << (i ? "," : "") << weights[i];
    std::cout << "]}\n";
    return errors ? 1 : 0;
} catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
}
