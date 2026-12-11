// An exact GF(4096) reference for the syndrome-to-residue calculation.
// Field-operation counters describe this CPU schedule. They do not estimate KMB paid.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Word = unsigned;
using Poly = std::vector<Word>;
constexpr unsigned order = 4095, width = 35;
std::array<Word, 2 * order> powers;
std::array<unsigned, order + 1> logs;
std::array<unsigned, order + 1> tr;
std::array<Word, order + 1> dual;

Word field_product(Word x, Word y) {
    return x && y ? powers[logs[x] + logs[y]] : 0;
}

void field_tables() {
    Word a = 1;
    for (unsigned i = 0; i != order; ++i) {
        powers[i] = powers[i + order] = a;
        logs[a] = i;
        a <<= 1;
        if (a & 4096) a ^= 0x1053;
    }
    if (a != 1 || logs[2048] != 11) throw std::logic_error("polynomial basis");
    for (Word x = 0; x <= order; ++x) {
        Word t = x, y = x;
        for (unsigned i = 1; i < 12; ++i) {
            y = field_product(y, y);
            t ^= y;
        }
        if (t > 1) throw std::logic_error("field trace");
        tr[x] = t;
    }
    std::array<bool, order + 1> found{};
    for (Word x = 0; x <= order; ++x) {
        Word m = 0;
        for (unsigned i = 0; i != 12; ++i) m |= tr[field_product(x, 1u << i)] << i;
        if (std::exchange(found[m], true)) throw std::logic_error("trace pairing");
        dual[m] = x;
    }
}

struct Counts {
    uint64_t products = 0;
    uint64_t inverses = 0;

    void add(const Counts& other) {
        products += other.products;
        inverses += other.inverses;
    }
};

struct Arithmetic {
    Counts run;

    Word mul(Word x, Word y) {
        run.products += x > 1 && y > 1;
        return field_product(x, y);
    }

    Word inv(Word x) {
        if (!x) throw std::logic_error("zero scalar inverse");
        run.inverses += x > 1;
        return powers[order - logs[x]];
    }
};

void trim(Poly& a) {
    while (!a.empty() && !a.back()) a.pop_back();
}

Word get(const Poly& a, unsigned i) { return i < a.size() ? a[i] : 0; }

Poly add(Poly a, const Poly& b) {
    a.resize(std::max(a.size(), b.size()));
    for (unsigned i = 0; i != b.size(); ++i) a[i] ^= b[i];
    trim(a);
    return a;
}

Poly scale(Poly a, Word f, Arithmetic& ct) {
    for (auto& x : a) x = ct.mul(x, f);
    trim(a);
    return a;
}

Poly product(const Poly& a, const Poly& b, Arithmetic& ct) {
    if (a.empty() || b.empty()) return {};
    Poly c(a.size() + b.size() - 1);
    for (unsigned i = 0; i != a.size(); ++i) {
        if (!a[i]) continue;
        for (unsigned j = 0; j != b.size(); ++j) c[i + j] ^= ct.mul(a[i], b[j]);
    }
    trim(c);
    return c;
}

std::pair<Poly, Poly> divide(Poly a, const Poly& b, Arithmetic& ct) {
    if (b.empty()) throw std::logic_error("zero polynomial divisor");
    if (a.size() < b.size()) return {{}, std::move(a)};
    Word inv = ct.inv(b.back());
    Poly q(a.size() - b.size() + 1);
    for (unsigned i = q.size(); i-- > 0;) {
        Word f = q[i] = ct.mul(a[i + b.size() - 1], inv);
        if (!f) continue;
        for (unsigned j = 0; j + 1 < b.size(); ++j) a[i + j] ^= ct.mul(f, b[j]);
    }
    a.resize(b.size() - 1);
    trim(a);
    trim(q);
    return {std::move(q), std::move(a)};
}

Poly rem(const Poly& a, const Poly& b, Arithmetic& ct) { return divide(a, b, ct).second; }

Poly exact_divide(const Poly& a, const Poly& b, Arithmetic& ct) {
    auto [q, r] = divide(a, b, ct);
    if (!r.empty()) throw std::logic_error("projector is not divisible by its complementary factor");
    return q;
}

Poly gcd(Poly a, Poly b, Arithmetic& ct) {
    while (!b.empty()) {
        Poly r = rem(a, b, ct);
        a = std::move(b);
        b = std::move(r);
    }
    return scale(a, ct.inv(a.back()), ct);
}

Poly inverse_mod(Poly a, Poly b, Arithmetic& ct) {
    const Poly modulus = b;
    a = rem(a, b, ct);
    Poly u{1}, v;
    while (!a.empty()) {
        auto [q, r] = divide(b, a, ct);
        b = std::move(a);
        a = std::move(r);
        Poly next = add(v, product(q, u, ct));
        v = std::move(u);
        u = std::move(next);
    }
    if (b.size() != 1) throw std::logic_error("CRT factors are not coprime");
    return rem(scale(v, ct.inv(b[0]), ct), modulus, ct);
}

Poly square_mod(const Poly& a, const Poly& p, Arithmetic& ct) {
    if (a.empty()) return {};
    Poly out(2 * a.size() - 1);
    for (unsigned i = 0; i != a.size(); ++i) out[2 * i] = field_product(a[i], a[i]);
    return rem(out, p, ct);
}

struct InterpolationGrid {
    std::vector<Poly> evaluation, coefficient;
};

const InterpolationGrid& grid(unsigned n) {
    static std::array<InterpolationGrid, 2 * width + 1> cache;
    auto& g = cache.at(n);
    if (!g.evaluation.empty()) return g;
    Arithmetic public_arithmetic;
    Poly nodes{1};
    for (unsigned i = 0; i != n; ++i) nodes = product(nodes, {i, 1}, public_arithmetic);
    for (unsigned t = 0; t != n; ++t) {
        Poly eval(n, 1);
        for (unsigned i = 1; i != n; ++i) eval[i] = field_product(eval[i - 1], t);
        auto polynomial = exact_divide(nodes, {t, 1}, public_arithmetic);
        Word value = 0;
        for (unsigned i = 0; i != n; ++i) value ^= field_product(polynomial[i], eval[i]);
        g.evaluation.push_back(std::move(eval));
        g.coefficient.push_back(scale(polynomial, public_arithmetic.inv(value), public_arithmetic));
    }
    return g;
}

Poly interpolated_product(const Poly& a, const Poly& b, Arithmetic& ct) {
    if (a.empty() || b.empty()) return {};
    const unsigned n = a.size() + b.size() - 1;
    const auto nonzero = [](const Poly& v) { return std::count_if(v.begin(), v.end(), [](Word x) { return x != 0; }); };
    if (nonzero(a) * nonzero(b) <= n) return product(a, b, ct);
    const auto& points = grid(n);
    Poly c(n);
    for (unsigned t = 0; t != n; ++t) {
        const auto& v = points.evaluation[t];
        Word at = 0, bt = 0;
        for (unsigned i = 0; i != a.size(); ++i) at ^= field_product(a[i], v[i]);
        for (unsigned i = 0; i != b.size(); ++i) bt ^= field_product(b[i], v[i]);
        const Word ab = ct.mul(at, bt);
        for (unsigned i = 0; i != n; ++i) c[i] ^= field_product(ab, points.coefficient[t][i]);
    }
    trim(c);
    return c;
}

Poly take(const Poly& p, unsigned from, unsigned stride, unsigned limit) {
    Poly out;
    for (unsigned k = from; k < p.size() && out.size() < limit; k += stride) out.push_back(p[k]);
    trim(out);
    return out;
}

// One reciprocal per monic modulus, then division by two convolution calls.
// Coefficient squaring and the fixed-point evaluation/interpolation are linear.
class MonicReduction {
    const Poly& p;
    Poly reciprocal{1};

  public:
    explicit MonicReduction(const Poly& monic) : p(monic) {
        if (p.size() < 2 || p.back() != 1) throw std::logic_error("nonmonic reduction modulus");
    }

    Poly reduce(const Poly& a, Arithmetic& ct) {
        if (a.size() < p.size()) return a;
        const unsigned need = a.size() - p.size() + 1;
        if (need < 6 || p.size() < 7) return rem(a, p, ct);
        const unsigned d = p.size() - 1;
        if (reciprocal.size() < need) {
            const Poly reversed(p.rbegin(), p.rend());
            while (reciprocal.size() < need) {
                const unsigned n = std::min<unsigned>(need, 2 * reciprocal.size());
                Poly squared = reciprocal;
                for (auto& c : squared) c = field_product(c, c);
                trim(squared);
                const auto even = interpolated_product(take(reversed, 0, 2, (n+1)/2), squared, ct);
                const auto odd = interpolated_product(take(reversed, 1, 2, n/2), squared, ct);
                const unsigned old = reciprocal.size();
                reciprocal.resize(n);
                for (unsigned i = old; i != n; ++i) reciprocal[i] = get(i & 1 ? odd : even, i/2);
            }
        }
        Poly high(a.rbegin(), a.rbegin()+need);
        Poly q = interpolated_product(high, take(reciprocal, 0, 1, need), ct);
        q.resize(need);
        std::reverse(q.begin(), q.end());
        trim(q);
        Poly rest = interpolated_product(q, take(p, 0, 1, d), ct);
        rest.resize(d);
        for (unsigned i = 0; i != d; ++i) rest[i] ^= a[i];
        trim(rest);
        return rest;
    }
};

// The auxiliary of the normalized Berlekamp–Massey state is retained, not recomputed.
using Moments = std::array<uint16_t, 2 * width>;
struct BM {
    Poly c{1}, b{1};
    unsigned rank = 0, k = 1;
    Word p = 1;
};

Word discrepancy(const Poly& c, const Moments& s, unsigned n, Arithmetic& ct) {
    Word disc = 0;
    for (unsigned j = 0; j < c.size() && j <= n; ++j) disc ^= ct.mul(c[j], s[n - j]);
    return disc;
}

void bm_step(BM& state, const Moments& s, unsigned i, Arithmetic& ct) {
    const Word disc = discrepancy(state.c, s, i, ct);
    if (!disc) {
        ++state.k;
        return;
    }
    const Word f = ct.mul(disc, ct.inv(state.p));
    Poly update = state.c;
    update.resize(std::max(update.size(), state.b.size() + state.k));
    for (unsigned j = 0; j != state.b.size(); ++j) update[j + state.k] ^= ct.mul(f, state.b[j]);
    trim(update);
    if (2 * state.rank <= i) {
        state.b = std::move(state.c);
        state.rank = i + 1 - state.rank;
        state.k = 0;
        state.p = disc;
    }
    state.c = std::move(update);
    ++state.k;
}

Poly reverse_degree(const Poly& poly, unsigned bound) {
    Poly result(bound + 1);
    for (unsigned i = 0; i != poly.size(); ++i) result.at(bound - i) = poly[i];
    trim(result);
    return result;
}

Poly polynomial_part(const Poly& p, const Moments& s, Arithmetic& ct) {
    Poly n(p.size() - 1);
    for (unsigned i = 0; i != n.size(); ++i)
        for (unsigned j = i + 1; j != p.size(); ++j) n[i] ^= ct.mul(p[j], s[j - i - 1]);
    trim(n);
    return n;
}

struct Rational { Poly p, n; };

struct Decoded {
    Rational fraction;
    int mode = 0;
    Counts shared, two_steps;
};

Decoded decode(const Moments& s, bool want_numerator) {
    Arithmetic initialization, shared, standard;
    BM first;
    for (unsigned i = 0; i < 68; ++i) bm_step(first, s, i, initialization);
    BM all = first;
    bm_step(all, s, 68, standard);
    bm_step(all, s, 69, standard);
    Poly p = reverse_degree(all.c, all.rank);
    Rational value{p, {}};
    int mode = 0;
    if (first.rank == 34) {
        const Word delta = discrepancy(first.c, s, 68, shared);
        if (delta) {
            const Word eta = discrepancy(first.c, s, 69, shared);
            const Word gamma = get(first.c, 1) ^ shared.mul(eta, shared.inv(delta));
            if (first.k < 2 || first.k > 35) throw std::logic_error("BM column shift");
            const Word lambda = shared.mul(delta, shared.inv(first.p));
            const Poly a = reverse_degree(first.c, 34);
            const Poly shifted_column = reverse_degree(first.b, 35 - first.k);
            auto combine = [&](const Poly& head, const Poly& tail) {
                Poly xhead = head;
                xhead.insert(xhead.begin(), 0);
                trim(xhead);
                return add(add(std::move(xhead), scale(head, gamma, shared)), scale(tail, lambda, shared));
            };
            value.p = combine(a, shifted_column);
            if (want_numerator) {
                // Apply the same two scalars to both Padé rows. In a fused implementation
                // the existing numerator rows are live. The reference derives them here.
                const auto n = polynomial_part(a, s, initialization);
                const auto r = polynomial_part(shifted_column, s, initialization);
                value.n = combine(n, r);
            }
            mode = 1;
        } else {
            value.p = reverse_degree(first.c, 34);
            mode = 2;
        }
    } else {
        shared.run = standard.run;
    }
    if (value.p != p) throw std::logic_error("shared rank completion differs from sequential BM");
    if (want_numerator) {
        const Poly n = polynomial_part(p, s, standard);
        if (mode == 1 && value.n != n) throw std::logic_error("shared numerator differs");
        if (mode != 1) value.n = n;
    }
    return {std::move(value), mode, shared.run, standard.run};
}

// Inverse DFT. All scalar multipliers here are fixed public coefficients.
Poly interpolate(const Word* values, unsigned stride, unsigned n, unsigned group_step) {
    if (n == 1) return {*values};
    const unsigned radix = n % 3 == 0 ? 3 : n % 5 == 0 ? 5 : n % 7 == 0 ? 7 : 13;
    const unsigned inner = n / radix;
    std::vector<Poly> parts;
    for (unsigned i = 0; i != radix; ++i)
        parts.push_back(interpolate(values + i * stride, stride * radix, inner, group_step * radix));
    Poly c(n);
    for (unsigned k = 0; k != n; ++k)
        for (unsigned i = 0; i != radix; ++i)
            c[k] ^= field_product(parts[i][k % inner], powers[order - (group_step * i * k) % order]);
    trim(c);
    c.resize(n);
    return c;
}

Poly dual_mask(const Poly& mask) {
    Poly values(order);
    for (unsigned i = 0; i != order; ++i) values[i] = field_product(dual[mask[i]], powers[order - i]);
    return values;
}

Poly norm_leaf_mask(const Poly& values, unsigned klass) {
    const Poly series = interpolate(values.data() + klass, 63, 65, 63);
    Poly result(65);
    for (unsigned i = 0; i != 65; ++i) result[i] = field_product(series[i], powers[order - (klass * i) % order]);
    trim(result);
    return result;
}

Word residue_pairing(const Poly& c, const Rational& f, Arithmetic& ct) {
    if (f.n.empty()) return 0;
    Poly r = rem(c, f.p, ct);
    const unsigned d = f.p.size() - 1;
    r.resize(d);
    Word value = 0;
    for (unsigned i = 0; i != f.n.size(); ++i) {
        const Word top = r.back();
        value ^= ct.mul(top, f.n[i]);
        if (i + 1 == f.n.size()) break;
        for (unsigned j = d - 1; j > 0; --j) r[j] = r[j - 1] ^ ct.mul(top, f.p[j]);
        r[0] = ct.mul(top, f.p[0]);
    }
    return value;
}

using Selectors = std::array<Poly, 6>;
std::array<Word, 6> norm_basis() {
    std::array<Word, 6> basis{};
    std::vector<Word> span{0};
    unsigned k = 0;
    for (unsigned i = 0; i != 63 && k < 6; ++i) {
        Word y = powers[65 * i];
        if (std::find(span.begin(), span.end(), y) != span.end()) continue;
        basis[k++] = y;
        for (unsigned j = 0, n = span.size(); j != n; ++j) span.push_back(y ^ span[j]);
    }
    if (k != 6) throw std::logic_error("GF64 basis");
    return basis;
}

unsigned class_bits(Word u, const std::array<Word, 6>& basis) {
    unsigned acc = 0;
    for (unsigned k = 0; k != 6; ++k) {
        Word x = field_product(basis[k], u), y = x;
        for (unsigned i = 1; i != 6; ++i) {
            y = field_product(y, y);
            x ^= y;
        }
        if (x > 1) throw std::logic_error("relative trace");
        acc |= x << k;
    }
    return acc;
}

Selectors projectors(const Poly& p, bool shared_nonzero_roots, Arithmetic& ct, bool blocked = false) {
    const auto basis = norm_basis();
    MonicReduction fast(p);
    const auto reduce = [&](const Poly& a) { return blocked ? fast.reduce(a, ct) : rem(a, p, ct); };
    const auto square_reduce = [&](const Poly& a) {
        if (!blocked) return square_mod(a, p, ct);
        if (a.empty()) return Poly{};
        Poly squared(2 * a.size()-1);
        for (unsigned i = 0; i != a.size(); ++i) squared[2*i] = field_product(a[i], a[i]);
        return reduce(squared);
    };
    Poly z(66);
    z[65] = 1;
    auto q = reduce(z);
    Selectors result;
    auto beta = basis;
    for (unsigned i = 0; i != 6; ++i) {
        for (unsigned j = 0; j != 6; ++j) {
            result[j].resize(std::max(result[j].size(), q.size()));
            for (unsigned k = 0; k != q.size(); ++k) result[j][k] ^= field_product(q[k], beta[j]);
            beta[j] = field_product(beta[j], beta[j]);
        }
        if (i != 5) q = square_reduce(q);
    }
    for (auto& e : result) {
        trim(e);
        if (shared_nonzero_roots) {
            // Raise to 64 through Frobenius. This preserves each 0/1 selector but
            // absorbs the whole primary factor, even when P has a repeated root.
            for (unsigned i = 0; i != 6; ++i) e = square_reduce(e);
        }
    }
    return result;
}

struct NormRun {
    Arithmetic common, projector_split, bezout_split, terminal;
    uint64_t branches = 0;
    bool blocked_reductions = false;
    std::ofstream* cut = nullptr;
    uint32_t shot = 0;
    uint8_t level = 0;
};

void record_division(std::ofstream& out, uint32_t shot, unsigned level, const Poly& divisor,
                     const Poly& dividend, const Poly& quotient) {
    const uint8_t d = divisor.size() - 1, k = level;
    out.write(reinterpret_cast<const char*>(&shot), sizeof shot);
    out.write(reinterpret_cast<const char*>(&k), sizeof k);
    out.write(reinterpret_cast<const char*>(&d), sizeof d);
    for (const auto& p : {divisor, dividend, quotient}) {
        std::array<uint16_t, width> words{};
        for (unsigned i = 0; i < std::min(p.size(), words.size()); ++i) words[i] = p[i];
        out.write(reinterpret_cast<const char*>(words.data()), sizeof words);
    }
    if (!out) throw std::runtime_error("cannot write physical test cut");
}

Word visit(const Rational& f, const Selectors& selectors, unsigned level,
           unsigned prefix, const std::array<unsigned, 64>& classes,
           const Poly& public_values, NormRun& counter) {
    if (f.n.empty()) return 0;
    if (level == 6) {
        if (!prefix) throw std::logic_error("padding has a nonzero rational numerator");
        return residue_pairing(norm_leaf_mask(public_values, classes[prefix]), f, counter.terminal);
    }
    MonicReduction reduce_here(f.p);
    const Poly e = counter.blocked_reductions ? reduce_here.reduce(selectors[level], counter.common)
                                             : rem(selectors[level], f.p, counter.common);
    if (e.empty()) return visit(f, selectors, level + 1, prefix, classes, public_values, counter);
    if (e == Poly{1}) return visit(f, selectors, level + 1, prefix | (1u << level), classes, public_values, counter);
    const Poly complement = add(e, {1});
    const Poly high = gcd(f.p, complement, counter.common);
    const Poly low = exact_divide(f.p, high, counter.common);
    if (high.size() < 2 || low.size() < 2) throw std::logic_error("nonconstant idempotent did not split");
    ++counter.branches;
    // e = low * inverse(low) mod high, as a polynomial of degree < deg(f.p).
    const Poly to_hi = exact_divide(e, low, counter.projector_split);
    const Poly to_lo = exact_divide(complement, high, counter.projector_split);
    const Poly legacy_hi = inverse_mod(low, high, counter.bezout_split);
    const Poly legacy_lo = inverse_mod(high, low, counter.bezout_split);
    if (to_hi != legacy_hi || to_lo != legacy_lo) throw std::logic_error("projector quotients differ from CRT inverses");
    if (counter.cut && level == counter.level && f.p.size() == width + 1) {
        record_division(*counter.cut, counter.shot, level, low, e, to_hi);
        record_division(*counter.cut, counter.shot, level, high, complement, to_lo);
    }
    auto make = [&](const Poly& factor, const Poly& inverse) {
        MonicReduction reduction(factor);
        const auto reduce = [&](const Poly& p) {
            return counter.blocked_reductions ? reduction.reduce(p, counter.common) : rem(p, factor, counter.common);
        };
        Poly numer = reduce(f.n);
        numer = reduce(counter.blocked_reductions ? interpolated_product(numer, inverse, counter.common)
                                                 : product(numer, inverse, counter.common));
        return Rational{factor, std::move(numer)};
    };
    const Rational left = make(low, to_lo), right = make(high, to_hi);
    return visit(left, selectors, level + 1, prefix, classes, public_values, counter) ^
           visit(right, selectors, level + 1, prefix | (1u << level), classes, public_values, counter);
}

constexpr unsigned poly_words = 70;
struct Case {
    uint32_t shot;
    uint8_t weight, band, was_error;
    Moments s;
    Poly mask;
    unsigned phase = 0;
};

bool get_case(std::istream& in, Case& c, bool phase) {
    if (in.peek() == EOF) return false;
    static_assert(std::endian::native == std::endian::little);
    in.read(reinterpret_cast<char*>(&c.shot), sizeof c.shot);
    in.read(reinterpret_cast<char*>(&c.weight), 1);
    in.read(reinterpret_cast<char*>(&c.band), 1);
    in.read(reinterpret_cast<char*>(&c.was_error), 1);
    in.read(reinterpret_cast<char*>(c.s.data()), 2 * poly_words);
    if (phase) {
        std::array<uint16_t, order> raw{};
        in.read(reinterpret_cast<char*>(raw.data()), 2 * order);
        c.mask.assign(raw.begin(), raw.end());
        c.phase = in.get();
    }
    if (!in || c.weight > 35 || c.band > 2 || c.was_error > 1 || c.phase > 1)
        throw std::runtime_error("invalid input row");
    return true;
}

Rational pad(const Rational& f, const Poly& h, Arithmetic& ct) {
    return {product(f.p, h, ct), product(f.n, h, ct)};
}

void counts_json(const Counts& c) {
    std::cout << "{\"nontrivial_products\":" << c.products << ",\"nonidentity_scalar_inverses\":" << c.inverses << "}";
}

// A full pass over the pinned two-salt syndrome files. Small masks are tested separately.
void rank_audit(const std::filesystem::path& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open moments file");
    Case x;
    uint64_t shots = 0;
    std::array<uint64_t, 3> modes{}, past_errors{}, short_errors{};
    Counts shared, sequential;
    while (get_case(in, x, false)) {
        if (x.shot != shots++) throw std::runtime_error("shot index mismatch");
        const auto res = decode(x.s, false);
        ++modes[res.mode];
        past_errors[res.mode] += x.was_error;
        short_errors[res.mode] += x.was_error && x.band == 0;
        Arithmetic check;
        if (res.fraction.p.size() != x.weight + 1) throw std::logic_error("locator degree differs");
        // A recurrence of the declared weight matching all 70 moments is unique
        // on the legal input set, by the rank-d Vandermonde factorization.
        const auto c = reverse_degree(res.fraction.p, x.weight);
        for (unsigned i = x.weight; i != x.s.size(); ++i)
            if (discrepancy(c, x.s, i, check)) throw std::logic_error("locator fails the raw syndrome recurrence");
        if (res.mode == 1) {
            shared.add(res.shared);
            sequential.add(res.two_steps);
        }
    }
    const auto jarray = [](const auto& a) {
        std::cout << '[' << a[0] << ',' << a[1] << ',' << a[2] << ']';
    };
    std::cout << "{\"shots\":" << shots << ",\"mode_order\":[\"BM_general\",\"fused_34_to_35\",\"retained_34\"],\"modes\":";
    jarray(modes);
    std::cout << ",\"historical_phase_errors\":"; jarray(past_errors);
    std::cout << ",\"historical_short_phase_errors\":"; jarray(short_errors);
    std::cout << ",\"shared_terminal_locator_only\":"; counts_json(shared);
    std::cout << ",\"sequential_terminal_locator_only\":"; counts_json(sequential);
    std::cout << ",\"degree_or_recurrence_errors\":0}\n";
}

void phase_audit(const std::filesystem::path& path, const char* cut_file) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open phase file");
    Case x;
    uint64_t shots = 0, historic = 0, short_errors = 0, collision_checks = 0;
    uint32_t previous = 0;
    NormRun norm, blocked_norm, collisions;
    blocked_norm.blocked_reductions = true;
    std::ofstream cuts;
    if (cut_file) {
        cuts.open(cut_file, std::ios::binary);
        if (!cuts) throw std::runtime_error("cannot open physical test cut output");
        norm.cut = &cuts;
    }
    Arithmetic direct, blocked_projectors, plain_projectors;
    const auto basis = norm_basis();
    std::array<unsigned, 64> classes{};
    for (unsigned i = 0; i != 63; ++i) classes[class_bits(powers[65 * i], basis)] = i;
    while (get_case(in, x, true)) {
        if (shots && x.shot <= previous) throw std::runtime_error("unordered or repeated phase-panel index");
        previous = x.shot;
        ++shots;
        historic += x.was_error;
        short_errors += x.was_error && x.band == 0;
        const Rational f = decode(x.s, true).fraction;
        Poly monomial(width - x.weight + 1);
        monomial.back() = 1;
        const Rational padded = pad(f, monomial, direct);
        const Poly values = dual_mask(x.mask);
        Poly c = interpolate(values.data(), 1, order, 1);
        trim(c);
        const Word expected = residue_pairing(c, padded, direct);
        norm.shot = x.shot;
        const auto plain = projectors(padded.p, false, plain_projectors);
        const auto blocked = projectors(padded.p, false, blocked_projectors, true);
        if (plain != blocked) throw std::logic_error("blocked norm selectors differ");
        const Word result = visit(padded, blocked, 0, 0, classes, values, norm);
        if (expected != result || tr[result] != x.phase) throw std::logic_error("rational or phase mismatch at " + std::to_string(x.shot));
        const Word grouped = visit(padded, blocked, 0, 0, classes, values, blocked_norm);
        if (grouped != result) throw std::logic_error("blocked branch reductions differ");
        if (x.weight > 0 && x.weight < width && collision_checks < 64) {
            // A deterministic, small algebra test: reuse a true factor as padding
            // on otherwise unchanged official inputs. No support enters decode.
            Word root = 0;
            for (Word a = 1; a <= order && !root; ++a) {
                Word y = 0;
                for (auto i = f.p.rbegin(); i != f.p.rend(); ++i) y = field_product(y, a) ^ *i;
                if (!y) root = a;
            }
            Poly h{1};
            for (unsigned i = x.weight; i < width; ++i) h = product(h, {root, 1}, collisions.common);
            const Rational repeated = pad(f, h, collisions.common);
            const Word paired = visit(repeated, projectors(repeated.p, true, collisions.common), 0, 0, classes, values, collisions);
            if (!root || paired != expected || residue_pairing(c, repeated, collisions.terminal) != expected)
                throw std::logic_error("shared-root padding mismatch");
            ++collision_checks;
        }
    }
    std::cout << "{\"shots\":" << shots << ",\"historical_phase_errors\":" << historic
              << ",\"historical_short_phase_errors\":" << short_errors << ",\"field_value_or_phase_errors\":0,\"shared_root_padding_checks\":"
              << collision_checks << ",\"nontrivial_binary_splits\":" << norm.branches << ",\"shared_norm_operations\":";
    counts_json(norm.common.run);
    std::cout << ",\"projector_divisions\":"; counts_json(norm.projector_split.run);
    std::cout << ",\"bezout_divisions\":"; counts_json(norm.bezout_split.run);
    std::cout << ",\"shared_local_phase\":"; counts_json(norm.terminal.run);
    std::cout << ",\"dense_padded_direct_phase\":"; counts_json(direct.run);
    std::cout << ",\"plain_norm_projectors\":"; counts_json(plain_projectors.run);
    std::cout << ",\"blocked_norm_projectors\":"; counts_json(blocked_projectors.run);
    std::cout << ",\"blocked_shared_norm_operations\":"; counts_json(blocked_norm.common.run);
    std::cout << "}\n";
}

int main(int argc, char** argv) {
    try {
        if (argc < 3 || argc > 4) throw std::runtime_error("usage: residue rank|phase INPUT.bin [CUTS.bin]");
        field_tables();
        const std::string mode = argv[1];
        if (mode == "rank") rank_audit(argv[2]);
        else if (mode == "phase") phase_audit(argv[2], argc == 4 ? argv[3] : nullptr);
        else throw std::runtime_error("unknown test mode");
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
