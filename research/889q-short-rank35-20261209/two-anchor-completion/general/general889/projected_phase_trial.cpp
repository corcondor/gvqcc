// SPDX-License-Identifier: Apache-2.0
// Full reversible phase trial for the regular projected continued-fraction
// chart. The reduction, continuation and coefficient synthesis run on the
// live syndrome. Singular pivots with a nonzero tail still need look-ahead.
#define main projected_cf_component
#include "projected_continued_fraction.cpp"
#undef main

namespace {

constexpr int flag = 888;
const Vec companions = word(0);
const Vec borrowed = word(1);
const Vec leading = word(71);
const Vec inverse_spare = word(73);
bool tower_scaling = false;
bool use_residue_norm = false;

const Tower &gf4096_tower() {
    static const Tower field = tower(12);
    return field;
}

void append_product(const Vec &input, const Vec &other, const Vec &output, bool controlled = false) {
    const auto begin = tape.size();
    bilinear(input, identity, other, identity, output);
    if (controlled) control_products(begin, flag, borrowed);
}

void add_inverse(const Vec &input, const Vec &output, int modulus_degree, bool unit_at_zero,
                 const Vec &workspace) {
    const unsigned extent = 1u << modulus_degree;
    Vec coefficients(extent);
    coefficients[0] = unit_at_zero;
    for (unsigned i = 1; i < extent; ++i) coefficients[i] = powerF(i, extent - 2, modulus_degree);
    for (unsigned bit = 1; bit < extent; bit <<= 1)
        for (unsigned i = bit; i < extent; ++i)
            if (i & bit) coefficients[i] ^= coefficients[i ^ bit];
    for (unsigned i = 0; i < extent; ++i) {
        const auto output_bits = select_bits(coefficients[i], output);
        if (output_bits.empty()) continue;
        for (std::size_t j = 1; j < output_bits.size(); ++j) cx(output_bits[0], output_bits[j]);
        mcx(select_bits(i, input), output_bits[0], workspace, false);
        for (std::size_t j = 1; j < output_bits.size(); ++j) cx(output_bits[0], output_bits[j]);
    }
}

void scale_anf(const std::vector<Vec> &targets, const Vec &scale) {
    if (targets.empty()) return;
    const auto init = tape.size();
    add_inverse(scale, inverse_spare, 12, true, borrowed);
    eqword(scale, 0, flag, borrowed, false);
    const auto ready = tape.size();
    // A determinant-one scaling pairs a live coefficient with a retained
    // anchor register. The paired register is restored by the inverse tape.
    for (const Vec &word : targets) {
        const auto add_right = [&]() {
            append_product(word, scale, companions);
            for (int i = 0; i < 12; ++i) cc(flag, word[i], companions[i]);
        };
        add_right();
        append_product(companions, inverse_spare, word);
        add_right();
        swap_value(companions, word);
    }
    undo(init, ready);
}

void swap_addresses(const Vec &bits, unsigned a, unsigned b) {
    const unsigned difference = a ^ b;
    const unsigned pivot = std::countr_zero(difference);
    const auto begin = tape.size();
    Vec controls;
    for (unsigned i = 0; i < bits.size(); ++i) {
        if (i == pivot) continue;
        if ((difference >> i) & 1) {
            cx(bits[pivot], bits[i]);
            if ((a >> pivot) & 1) a ^= 1u << i;
        }
        controls.push_back(bits[i]);
        if (!((a >> i) & 1)) x(bits[i]);
    }
    const auto ready = tape.size();
    mcx(controls, bits[pivot], borrowed, false);
    undo(begin, ready);
}

void permute_six(const Vec &bits, const Vec &desired) {
    Vec current(64);
    std::iota(current.begin(), current.end(), 0);
    for (int i = 0; i < 64; ++i) {
        if (current[i] == desired[i]) continue;
        const auto next = std::find(current.begin() + i + 1, current.end(), desired[i]);
        if (next == current.end()) throw logic_error("nonbijective GF64 chart");
        swap_addresses(bits, current[i], *next);
        std::swap(current[i], *next);
    }
}

int generator_six() {
    for (int x = 2; x < 64; ++x)
        if (powerF(x, 21, 6) != 1 && powerF(x, 9, 6) != 1) return x;
    throw logic_error("missing GF64 generator");
}

Vec log_chart() {
    const int generator = generator_six();
    Vec out(64,63);
    for (int power = 0; power < 63; ++power) out[powerF(generator,power,6)] = power;
    return out;
}

void control_linear(std::size_t first, int gate_control) {
    for (std::size_t i = first; i < tape.size(); ++i) {
        auto &gate = tape[i];
        if (gate.op != 33) throw logic_error("linear chart should emit only CX");
        gate = {49, U(gate_control), gate.a, gate.b};
    }
}

void scale_six(const Vec &word, int factor, int gate_control = -1) {
    const auto begin = tape.size();
    Vec columns(64);
    for (int i = 0; i < 64; ++i) columns[i] = multiplyF(i,factor,6);
    linear_transform(word, columns);
    if (gate_control >= 0) control_linear(begin, gate_control);
}

void scale_log_six(const Vec &word, const Vec &log) {
    static const int generator = generator_six();
    for (int j = 0; j < 6; ++j) scale_six(word, powerF(generator,1<<j,6), log[j]);
}

void scale_eta(const Vec &word, int delta, bool inverse) {
    const auto begin = tape.size();
    const int delta_inverse = powerF(delta,62,6);
    Vec map(4096);
    for (int i = 0; i < 12; ++i) {
        const int a = (1<<i) & 63, b = (1<<i)>>6;
        const int out_low = inverse ? b ^ multiplyF(a,delta_inverse,6) : multiplyF(b,delta,6);
        const int out_high = inverse ? multiplyF(a,delta_inverse,6) : a ^ b;
        map[1<<i] = out_low | (out_high<<6);
    }
    linear_transform(word,map);
    control_linear(begin,flag);
}

// The two GF64 diagonal factors are encoded on six-bit registers. This
// applies the scalar to all live coefficients with a shared factorisation.
void scale_tower(const std::vector<Vec> &targets, const Vec &scale) {
    if (targets.empty()) return;
    const Tower field = tower(12);
    const auto A = subvec(scale,0,6), B = subvec(scale,6,6);
    const auto q = range(876,6), d = range(882,6);
    const auto setup_chart = tape.size();
    linear_transform(scale,field.to);
    eqword(A,0,flag,borrowed,false);
    eqword(scale,0,flag,borrowed,false); // a zero scalar uses the unit
    scale_eta(scale,field.delta,false);
    const auto ready_chart = tape.size();

    // Factor multiplication by A+B*eta into two triangular shears and
    // diagonal factors A and (A*A+A*B+delta*B*B)/A.
    const auto setup_factors = tape.size();
    add_inverse(A,d,6,true,borrowed);
    smul(B,d,q,t6);
    add_inverse(A,d,6,true,borrowed);
    smul(B,q,d,t6);
    scale_six(d,field.delta);
    for (int j = 0; j < 6; ++j) {
        cx(A[j],d[j]);
        cx(B[j],d[j]);
    }
    const auto ready_factors = tape.size();
    const int inv_delta = powerF(field.delta,62,6);
    std::vector<std::pair<Vec,Vec>> halves;
    for (const auto &word : targets) {
        linear_transform(word,field.to);
        const auto x = subvec(word,0,6), y = subvec(word,6,6);
        scale_six(x,inv_delta);
        smul(q,y,x,t6);
        scale_six(x,field.delta);
        halves.emplace_back(x,y);
    }
    const auto encode = tape.size();
    static const auto log = log_chart();
    permute_six(A,log);
    permute_six(d,log);
    const auto encoded = tape.size();
    for (const auto &[x,y] : halves) {
        scale_log_six(x,A);
        scale_log_six(y,d);
    }
    undo(encode,encoded);
    for (const auto &[x,y] : halves) smul(q,x,y,t6);
    undo(setup_factors,ready_factors);
    for (const auto &word : targets) {
        scale_eta(word,field.delta,true);
        linear_transform(word,field.from);
    }
    undo(setup_chart,ready_chart);
}

void scale_live(const std::vector<Vec> &targets, const Vec &scale) {
    if (tower_scaling) scale_tower(targets,scale);
    else scale_anf(targets,scale);
}

void swap_if(const Vec &a, const Vec &b) {
    for (int i = 0; i < 12; ++i) cswap(flag, a[i], b[i]);
}

struct Fraction {
    std::vector<Vec> numerator;
    std::vector<Vec> denominator; // the leading coefficient is in its own word
};

Fraction synthesise() {
    Fraction fraction{{word(72)}, {word(70)}};
    for (int i = 33; i >= 0; --i) {
        const auto gamma = word(2 + 2*i);
        const auto alpha = word(3 + 2*i);
        auto &n = fraction.numerator;
        auto &d = fraction.denominator;
        const auto selector_scratch = share_projected_intermediates ? range(876,10) : borrowed;
        eqword(gamma, 0, flag, selector_scratch, share_projected_intermediates);
        x(flag);
        if (share_projected_intermediates)
            for (int k = 0; k < 12; ++k) cc(flag, alpha[k], inverse_spare[k]);
        for (std::size_t j = 0; j < n.size(); ++j) {
            if (share_projected_intermediates) append_product(inverse_spare, d[j], n[j]);
            else append_product(alpha, d[j], n[j], true);
            if (j > 0) for (int k = 0; k < 12; ++k) cc(flag, d[j - 1][k], n[j][k]);
        }
        if (share_projected_intermediates)
            for (int k = 0; k < 12; ++k) cc(flag, alpha[k], inverse_spare[k]);
        x(flag);
        eqword(gamma, 0, flag, selector_scratch, share_projected_intermediates);
        scale_live({alpha}, leading);
        eqword(gamma, 0, flag, borrowed, false);
        x(flag);
        for (int k = 0; k < 12; ++k) cc(flag, d.back()[k], alpha[k]);
        x(flag);
        eqword(gamma, 0, flag, borrowed, false);
        scale_live(d, gamma);
        scale_live({gamma}, leading);
        eqword(gamma, 0, flag, borrowed, false);
        for (std::size_t j = 0; j < n.size(); ++j) swap_if(n[j], d[j]);
        swap_if(alpha, n.back());
        for (std::size_t j = n.size(); --j > 0;) swap_if(n[j], n[j-1]);
        eqword(gamma, 0, flag, borrowed, false);
        n.push_back(alpha);
        d.push_back(gamma);
        std::swap(n, d);
    }
    return fraction;
}

void evaluate_into(const std::vector<Vec> &coefficients, int at, int derivative,
                   bool projective_lead) {
    const auto &out = coefficients.at(derivative);
    for (int j = derivative + 1; j < int(coefficients.size()); ++j)
        if ((j & derivative) == derivative)
            add_constant_product(coefficients[j], out, pw(at, j-derivative));
    if (!projective_lead || (int(coefficients.size()) & derivative) != derivative) return;
    const int scale = pw(at, int(coefficients.size())-derivative);
    add_constant_product(leading, out, scale);
    eqword(leading, 0, flag, borrowed, false);
    for (int j = 0; j < 12; ++j)
        if ((scale >> j) & 1) cx(flag, out[j]);
    eqword(leading, 0, flag, borrowed, false);
}

int trace_six(int number) {
    int trace = number;
    for (int j = 1; j < 6; ++j) {
        number = multiplyF(number, number, 6);
        trace ^= number;
    }
    return trace;
}

int trace_twelve(int number) {
    int trace = number;
    for (int j = 1; j < 12; ++j) {
        number = mul(number, number);
        trace ^= number;
    }
    return trace;
}

int dual_six(int number) {
    int bits = 0;
    for (int j = 0; j < 6; ++j) bits |= trace_six(multiplyF(number, 1<<j, 6)) << j;
    return bits;
}

const Vec &six_trace_coordinates() {
    static const Vec coordinates = [] {
        Vec result(64);
        for (int i = 0; i < 64; ++i) result[i] = dual_six(i);
        return result;
    }();
    return coordinates;
}

void field_phase(const Vec &a, const Vec &b) {
    // Convert the right input to the dual coordinates for binary dot.
    const auto begin = tape.size();
    linear_transform(b,six_trace_coordinates());
    const auto ready = tape.size();
    for (int j = 0; j < 6; ++j) tape.push_back({48, U(flag), U(a[j]), U(b[j])});
    undo(begin, ready);
}

struct MaskProducts {
    std::array<int,12> low{}, high{};
};

MaskProducts mask_products(int point) {
    const Tower &field = gf4096_tower();
    const int inv = pw(point, 4094);
    static const Vec from_dual = [] {
        const auto &trace = six_trace_coordinates();
        Vec result(64);
        for (int i = 0; i < 64; ++i) result[trace[i]] = i;
        return result;
    }();
    MaskProducts result;
    for (int bit = 0; bit < 12; ++bit) {
        int a = 0, b = 0;
        for (int column = 0; column < 6; ++column) {
            a |= ((mul(inv, field.from[1<<column]) >> bit) & 1) << column;
            b |= ((mul(inv, field.from[1<<(column+6)]) >> bit) & 1) << column;
        }
        result.low[bit] = from_dual[a];
        result.high[bit] = from_dual[b];
    }
    return result;
}

void mask_field_add(const Vec &input, const Vec &output, int position,
                    const std::array<int,12> &columns) {
    static const auto image_of_product = [] {
        std::array<std::array<int,6>,64> images{};
        for (int a = 0; a < 64; ++a)
            for (int bit = 0; bit < 6; ++bit)
                images[a][bit] = multiplyF(a,1<<bit,6);
        return images;
    }();
    for (int control = 0; control < 12; ++control)
        for (int i = 0; i < 6; ++i) {
            const int image = image_of_product[columns[control]][i];
            for (int j = 0; j < 6; ++j)
                if ((image >> j) & 1)
                    tape.push_back({161, U(input[i]), U(output[j]), 0, U(12*position+control)});
        }
}

void residue_phase(const Vec &n, const Vec &d, int position, int point) {
    const Tower &field = gf4096_tower();
    const auto init = tape.size();
    linear_transform(n, field.to);
    linear_transform(d, field.to);
    const auto A = subvec(d, 0, 6), B = subvec(d, 6, 6);
    const auto C = subvec(n, 0, 6), D = subvec(n, 6, 6);
    const auto u = range(876, 6), v = range(882, 6);
    const auto mask = mask_products(point);
    auto c_B = mask.low, d_B = mask.low;
    for (int i = 0; i < 12; ++i) {
        c_B[i] ^= mask.high[i];
        d_B[i] = multiplyF(d_B[i], field.delta, 6);
    }
    auto term = [&](const Vec &factor, const auto &left_mask, const auto &right_mask) {
        const auto start = tape.size();
        mask_field_add(C, v, position, left_mask);
        mask_field_add(D, v, position, right_mask);
        const auto finish = tape.size();
        smul(factor, v, u, t6);
        undo(start, finish);
    };
    term(A, mask.low, mask.high);
    term(B, c_B, d_B);
    anf(A, v, {}, 1, [](int x){ return multiplyF(x, x, 6); });
    anf(B, v, {}, 1, [&](int x){ return multiplyF(field.delta, multiplyF(x,x,6), 6); });
    smul(A,B,v,t6);
    const auto prepared = tape.size();
    const auto dirty_inverse = subvec(companions, 0, 6);
    field_phase(u, dirty_inverse);
    const auto prepend_inverse = tape.size();
    add_inverse(v, dirty_inverse, 6, false, borrowed);
    const auto finish_inverse = tape.size();
    field_phase(u, dirty_inverse);
    undo(prepend_inverse, finish_inverse);
    undo(init, prepared);
}

void residue_norm_phase(const Vec &n, const Vec &d, const Vec &root, int position, int point) {
    const Tower &field = gf4096_tower();
    const auto begin = tape.size();
    linear_transform(n,field.to);
    linear_transform(d,field.to);
    const auto a = subvec(d,0,6), b = subvec(d,6,6);
    const auto c = subvec(n,0,6), e = subvec(n,6,6);
    const auto numerator = subvec(root,0,6), norm = subvec(root,6,6);
    const auto temporary = range(877,6);
    const auto mask = mask_products(point);
    auto low_b = mask.low, high_b = mask.low;
    for (int i = 0; i < 12; ++i) {
        low_b[i] ^= mask.high[i];
        high_b[i] = multiplyF(high_b[i],field.delta,6);
    }
    const auto accumulate = [&](const Vec &factor, const auto &left, const auto &right) {
        const auto start = tape.size();
        mask_field_add(c,temporary,position,left);
        mask_field_add(e,temporary,position,right);
        const auto masked = tape.size();
        smul(factor,temporary,numerator,t6);
        undo(start,masked);
    };
    accumulate(a,mask.low,mask.high);
    accumulate(b,low_b,high_b);
    anf(a,norm,{},1,[](int z){return multiplyF(z,z,6);});
    anf(b,norm,{},1,[&](int z){return multiplyF(field.delta,multiplyF(z,z,6),6);});
    smul(a,b,norm,t6);
    inplace_inverse64(norm,range(883,3));
    const auto ready = tape.size();
    // On the marked subspace, the old D(x) was zero. Its two halves now
    // hold the mask-weighted conjugate product and the inverse norm.
    field_phase(numerator,norm);
    undo(begin,ready);
}

void mark_root(const Fraction &fraction, int index, int point) {
    const auto begin = tape.size();
    for (int j : {0,1,2}) evaluate_into(fraction.denominator, point, j, true);
    for (int j : {0,1}) evaluate_into(fraction.numerator, point, j, false);
    const auto ready = tape.size();
    const auto d = fraction.denominator;
    const auto n = fraction.numerator;
    eqword(d[0], 0, flag, borrowed, false);
    residue_phase(n[0], d[1], index, point);
    eqword(d[0], 0, flag, borrowed, false);
    // A single extra ghost factor can coincide with a projected root. In
    // that case use the next Hasse derivatives to recover its residue.
    auto pair = d[0], scratch = companions;
    pair.insert(pair.end(), d[1].begin(), d[1].end());
    scratch.insert(scratch.end(), borrowed.begin(), borrowed.end());
    eqword(pair, 0, flag, scratch, false);
    residue_phase(n[1], d[2], index, point);
    eqword(pair, 0, flag, scratch, false);
    undo(begin, ready);
}

void mark_root_shared(const Fraction &fraction, int index, int point, bool implicit_lead = true) {
    const auto &d = fraction.denominator;
    const auto &n = fraction.numerator;
    const auto begin = tape.size();
    for (int j : {0,1,2}) evaluate_into(d, point, j, implicit_lead);
    for (int j : {0,1}) evaluate_into(n, point, j, false);
    eqword(d[0], 0, flag, use_residue_norm ? range(876,10) : borrowed, use_residue_norm);
    constexpr int double_root = 876;
    eqword(d[1], 0, double_root, use_residue_norm ? range(877,10) : borrowed, use_residue_norm);
    for (int bit = 0; bit < 12; ++bit) {
        cswap(double_root, d[1][bit], d[2][bit]);
        cswap(double_root, n[0][bit], n[1][bit]);
    }
    const auto selected = tape.size();
    if (use_residue_norm) {
        residue_norm_phase(n[0],d[1],d[0],index,point);
        undo(begin,selected);
        return;
    }
    // D(x) is already zero on the marked subspace. Its register can hold
    // the inverse there; off that subspace all these writes are uncomputed.
    inverse12(d[1], d[0], range(877,9));
    const auto reciprocal = tape.size();
    auto mask = range(877,11);
    mask.push_back(companions[0]); // borrowed, removed by a phase before the XOR
    tape.push_back({48, U(flag), U(d[0][11]), U(mask[11])});
    const auto mask_begin = tape.size();
    const int inv = pw(point,4094);
    for (int i = 0; i < 12; ++i) {
        const int scaled_basis = mul(1 << i, inv);
        for (int j = 0; j < 12; ++j) {
            int coefficient = mul(scaled_basis, 1 << j);
            while (coefficient) {
                const int mask_bit = std::countr_zero(unsigned(coefficient));
                tape.push_back({161, U(n[0][j]), U(mask[i]), 0, U(12 * index + mask_bit)});
                coefficient &= coefficient - 1;
            }
        }
    }
    const auto mask_ready = tape.size();
    for (int i = 0; i < 12; ++i) tape.push_back({48, U(flag), U(d[0][i]), U(mask[i])});
    undo(mask_begin, mask_ready);
    undo(selected, reciprocal);
    undo(begin, selected);
}

std::vector<int> trace_order() {
    std::vector<int> indices(4095);
    std::iota(indices.begin(), indices.end(), 0);
    std::array<int,4095> labels{};
    std::array<unsigned,12> trace_masks{};
    const int scalar = pw(2,371);
    for (int bit = 0; bit < 12; ++bit)
        for (int k = 0; k < 12; ++k)
            trace_masks[bit] |= unsigned(trace_twelve(mul(scalar,mul(1<<bit,1<<k)))) << k;
    int point=1;
    for (int index : indices) {
        for (int bit = 0; bit < 12; ++bit)
            labels[index] |= (std::popcount(trace_masks[bit]&unsigned(point)) & 1) << bit;
        point=mul(point,2);
    }
    std::sort(indices.begin(), indices.end(),
              [&](int a,int b){return labels[a]<labels[b];});
    return indices;
}

Vec multiply_polynomials(const Vec &a, const Vec &b) {
    Vec out(a.size()+b.size()-1);
    for (std::size_t i = 0; i < a.size(); ++i)
        for (std::size_t j = 0; j < b.size(); ++j)
            out[i+j] ^= mul(a[i],b[j]);
    return out;
}

Vec vanishing_polynomial(const Vec &order, int first, int last) {
    Vec result{1};
    for (int i = first; i < last; ++i)
        result = multiply_polynomials(result, {pw(2,order[i]),1});
    return result;
}

void embed_remainder(std::vector<Vec> &words, const Vec &modulus, bool implicit_lead) {
    const std::size_t length = modulus.size()-1;
    if (length >= words.size()) throw logic_error("trace remainder must lower the degree bound");
    Vec power(length);
    power[0] = 1;
    for (std::size_t degree = 0; degree <= words.size(); ++degree) {
        if (degree >= length && degree < words.size()) {
            for (std::size_t j = 0; j < length; ++j)
                if (power[j]) add_constant_product(words[degree],words[j],power[j]);
        } else if (degree == words.size() && implicit_lead) {
            eqword(leading,0,flag,use_residue_norm ? range(876,10) : borrowed,use_residue_norm);
            for (std::size_t j = 0; j < length; ++j) {
                if (!power[j]) continue;
                add_constant_product(leading,words[j],power[j]);
                for (int bit = 0; bit < 12; ++bit)
                    if ((power[j] >> bit) & 1) cx(flag,words[j][bit]);
            }
            eqword(leading,0,flag,use_residue_norm ? range(876,10) : borrowed,use_residue_norm);
        }
        const int carry = power.back();
        for (std::size_t j = length-1; j > 0; --j) power[j] = power[j-1] ^ mul(carry,modulus[j]);
        power[0] = mul(carry,modulus[0]);
    }
    words.resize(length);
}

// In each public trace class, every point is a root of V. Reducing D modulo
// V^3 and N modulo V^2 preserves the Hasse coefficients used by the residue.
// The retained high coefficients allow both children's remainders to be
// formed in place and uncomputed. A leaf discovers a root on the live input.
void mark_trace_region(Fraction fraction, const Vec &order, int first, int last,
                       int trace_base, int trace_width, bool implicit_lead) {
    if (first == last) return;
    const auto begin = tape.size();
    const auto v = vanishing_polynomial(order,first,last);
    const auto v2 = multiply_polynomials(v,v);
    const auto v3 = multiply_polynomials(v2,v);
    if (v3.size()-1 < fraction.denominator.size()) {
        embed_remainder(fraction.denominator,v3,implicit_lead);
        implicit_lead = false;
    }
    if (v2.size()-1 < fraction.numerator.size()) embed_remainder(fraction.numerator,v2,false);
    const auto reduced = tape.size();
    if (last-first == 1) {
        mark_root_shared(fraction,order[first],pw(2,order[first]),implicit_lead);
    } else {
        const int half = trace_width/2;
        const int middle = std::clamp(trace_base+half-1,first,last);
        mark_trace_region(fraction,order,first,middle,trace_base,half,implicit_lead);
        mark_trace_region(fraction,order,middle,last,trace_base+half,half,implicit_lead);
    }
    undo(begin,reduced);
}

// The order of the coefficient registers depends only on the loop bounds.
Fraction phase_layout() {
    Fraction layout{{word(72)}, {word(70)}};
    for (int i = 33; i >= 0; --i) {
        layout.numerator.push_back(word(3+2*i));
        layout.denominator.push_back(word(2+2*i));
        std::swap(layout.numerator, layout.denominator);
    }
    return layout;
}

} // namespace

int main(int argc, char **argv) try {
    if (argc < 3) throw runtime_error("usage: projected_phase_trial decode PATH INVERSE [--tower-scale|--reuse-intermediates] | mark PATH START STOP [--shared-inverse|--trace-remainders|--trace-norm]");
    const std::string mode = argv[1];
    if (mode == "decode" && (argc == 4 || argc == 5)) {
        const std::string variant = argc == 5 ? argv[4] : "";
        if (!variant.empty() && variant != "--tower-scale" && variant != "--reuse-intermediates")
            throw runtime_error("unknown decoding flag");
        tower_scaling = argc == 5;
        share_projected_intermediates = variant == "--reuse-intermediates";
        const int a = pw(2,127), b = pw(2,3125);
        project(a,b);
        for (int j = 0; j < 34; ++j) {
            normalise(2 + 2*j);
            invert_series(2 + 2*j);
        }
        anchor_continuation(a,b,true);
        synthesise();
        write_kmb(tape, argv[2]);
        std::reverse(tape.begin(), tape.end());
        write_kmb(tape, argv[3]);
    } else if (mode == "mark" && (argc == 5 || argc == 6)) {
        const std::string marker = argc == 6 ? argv[5] : "";
        if (!marker.empty() && marker != "--shared-inverse" && marker != "--trace-remainders" && marker != "--trace-norm")
            throw runtime_error("unknown marker flag");
        const int start = stoi(argv[3]), stop = stoi(argv[4]);
        if (start < 0 || stop <= start || stop > 4095) throw runtime_error("invalid trace range");
        const auto order = trace_order();
        const auto fraction = phase_layout();
        use_residue_norm = marker == "--trace-norm";
        if (marker == "--trace-remainders" || use_residue_norm) {
            constexpr int class_width = 8;
            for (int i = start; i < stop; ) {
                const int base = (i+1) & ~(class_width-1);
                const int end = std::min(stop,base+class_width-1);
                mark_trace_region(fraction,order,i,end,base,class_width,true);
                i = end;
            }
        } else {
            for (int i = start; i < stop; ++i) {
                if (marker == "--shared-inverse") mark_root_shared(fraction,order[i],pw(2,order[i]));
                else mark_root(fraction,order[i],pw(2,order[i]));
            }
        }
        write_kmb(tape, argv[2]);
    } else {
        throw runtime_error("invalid mode or arguments");
    }
    return 0;
} catch (const std::exception &error) {
    cerr << error.what() << '\n';
    return 1;
}
