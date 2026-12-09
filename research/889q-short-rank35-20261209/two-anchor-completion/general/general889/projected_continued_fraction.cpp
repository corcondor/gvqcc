// SPDX-License-Identifier: Apache-2.0
// In-place continued-fraction transform of the 68 projected moments.
// Each pair is the leading coefficient and the next diagonal coefficient.
// This emits the regular-chart transform, ending at continuation coefficients.
// The unit used on a zero pivot keeps the transform reversible. A nonzero
// tail at that pivot still needs a different Padé step to decode it.
#include "inverse12.hpp"

namespace {

constexpr int syndrome_words = 70;
constexpr int field_width = 12;
const Vec identity = basis_image(1);
const Vec inverse_word = range(840, field_width);
const Vec temporary_word = range(852, field_width);
const Vec inverse_scratch = range(864, 9);
const Vec zero_scratch = range(873, 10);
constexpr int zero_flag = 883;
bool share_projected_intermediates = false;

Vec word(int index) {
    return range(field_width * index, field_width);
}

void scale_constant(const Vec &value, int factor) {
    Vec map(1 << field_width);
    for (int bit = 0; bit < field_width; ++bit) map[1 << bit] = mul(1 << bit, factor);
    linear_transform(value, map);
}

void add_linear(const Vec &from, const Vec &into, const Vec &columns) {
    for (int a = 0; a < field_width; ++a)
        for (int b = 0; b < field_width; ++b)
            if ((columns[a] >> b) & 1) cx(from[a], into[b]);
}

void add_constant_product(const Vec &from, const Vec &into, int factor) {
    Vec columns(field_width);
    for (int bit = 0; bit < field_width; ++bit) columns[bit] = mul(1 << bit, factor);
    add_linear(from, into, columns);
}

void swap_value(const Vec &a, const Vec &b) {
    for (int bit = 0; bit < field_width; ++bit) {
        cx(a[bit], b[bit]);
        cx(b[bit], a[bit]);
        cx(a[bit], b[bit]);
    }
}

void control_products(std::size_t begin, int flag, const Vec &borrow) {
    const Tape block(tape.begin() + begin, tape.end());
    tape.resize(begin);
    for (const auto &gate : block) {
        if (gate.op == 49)
            mcx({flag, int(gate.a), int(gate.b)}, gate.t, borrow, false);
        else
            tape.push_back(gate);
    }
}

void project(int a, int b) {
    for (int position = syndrome_words - 1; position >= 2; --position) {
        add_constant_product(word(position - 1), word(position), a ^ b);
        add_constant_product(word(position - 2), word(position), mul(a, b));
    }
}

void normalise(int first) {
    const auto lead = word(first);
    const auto setup = tape.size();
    inverse12(lead, inverse_word, inverse_scratch);
    eqword(lead, 0, zero_flag, zero_scratch, true);
    cx(zero_flag, inverse_word[0]); // use the unit when the leading coefficient vanishes
    if (share_projected_intermediates) cx(zero_flag, lead[0]);
    const auto ready = tape.size();
    for (int index = first + 1; index < syndrome_words; ++index) {
        const auto value = word(index);
        bilinear(value, identity, inverse_word, identity, temporary_word);
        swap_value(value, temporary_word);
        bilinear(value, identity, lead, identity, temporary_word);
        if (!share_projected_intermediates)
            for (int j = 0; j < field_width; ++j) cc(zero_flag, value[j], temporary_word[j]);
    }
    undo(setup, ready);
}

void series_term(int first, int index, int step, int multiplier, const Vec &frobenius) {
    const int left = index - step * multiplier;
    const auto target = word(first + index);
    const auto source = word(first + multiplier);
    if (left == 0) {
        add_linear(source, target, frobenius);
    } else if (left == multiplier) {
        add_linear(source, temporary_word, identity);
        bilinear(temporary_word, frobenius, source, identity, target);
        add_linear(source, temporary_word, identity);
    } else {
        bilinear(source, frobenius, word(first + left), identity, target);
    }
}

struct PolynomialProductTerm { unsigned left, right, output; };

std::vector<PolynomialProductTerm> karatsuba_terms(int width) {
    if (width == 1) return {{1,1,1}};
    const int h = width / 2;
    std::vector<PolynomialProductTerm> out;
    for (const auto &t : karatsuba_terms(h)) {
        const unsigned middle = t.output << h;
        out.push_back({t.left, t.right, t.output ^ middle});
        out.push_back({t.left << h, t.right << h, (t.output << width) ^ middle});
        out.push_back({t.left ^ (t.left << h), t.right ^ (t.right << h), middle});
    }
    return out;
}

void middle_product(int first, int step, int residue, int source_base, int target_base,
                    int outputs, const Vec &frobenius) {
    constexpr int width = 8;
    static const auto terms = karatsuba_terms(width);
    const int left_control = temporary_word[0], right_control = temporary_word[1];
    const int right_base = target_base-source_base-width+1;
    for (const auto &term : terms) {
        for (const auto &part : product_terms) {
            Vec target;
            for (int out = 0; out < outputs; ++out) {
                if (!(term.right & (1u << (width-1-out)))) continue;
                const auto dest = word(first + step*(target_base+out)+residue);
                const auto wires = select_bits(part[2],dest);
                target.insert(target.end(),wires.begin(),wires.end());
            }
            if (target.empty()) continue;
            const auto right_mask = ::project(part[1],frobenius);
            const auto begin = tape.size();
            for (int l = 0; l < width; ++l) {
                if (!(term.left & (1u << l))) continue;
                const int pos = step*(source_base+l)+residue;
                if (pos == 0) {
                    if (part[0] & 1) x(left_control); // the implicit unit coefficient
                } else {
                    for (int wire : select_bits(part[0],word(first+pos))) cx(wire,left_control);
                }
            }
            const auto left_ready = tape.size();
            for (int j = 0; j < 2*width-1; ++j) {
                if (!(term.output & (1u << (2*width-2-j)))) continue;
                const int pos = right_base+j;
                if (pos > target_base+outputs-1) continue;
                for (int wire : select_bits(right_mask,word(first+pos))) cx(wire,right_control);
            }
            const auto ready = tape.size();
            if (left_ready != begin && ready != left_ready) multiout({left_control,right_control},target);
            undo(begin,ready);
        }
    }
}

// H^256=1 modulo z^68 for any unit H. Apply the factors 3, 5 and 17
// of 255. On a block above the low coefficients, transposed Karatsuba
// shares products across eight consecutive targets of the same residue.
void invert_series(int first) {
    constexpr int width = 8;
    for (int step : {2, 4, 16}) {
        const auto frobenius = basis_image(step);
        const int last = syndrome_words-first-1;
        if (!share_projected_intermediates) {
            for (int i = last; i >= step; --i)
                for (int j = 1; j <= i/step; ++j) series_term(first,i,step,j,frobenius);
            continue;
        }
        for (int block = (last/step/width)*width; block >= width; block -= width) {
            for (int residue = 0; residue < step; ++residue) {
                if (step*block+residue > last) break;
                const int outputs = std::min(width,(last-residue)/step-block+1);
                for (int index = block+outputs-1; index >= block; --index)
                    for (int j = 1; j <= index-block; ++j)
                        series_term(first,step*index+residue,step,j,frobenius);
                for (int lower = 0; lower < block; lower += width) {
                    if (outputs >= 5) {
                        middle_product(first,step,residue,lower,block,outputs,frobenius);
                    } else {
                        for (int index = block; index < block+outputs; ++index)
                            for (int l = lower; l < lower+width; ++l)
                                series_term(first,step*index+residue,step,index-l,frobenius);
                    }
                }
            }
        }
        for (int i = std::min(last,step*width-1); i >= step; --i)
            for (int j = 1; j <= i/step; ++j) series_term(first,i,step,j,frobenius);
    }
}

// Multiply (left,right) by (1/sqrt(scale),sqrt(scale)). The 2x2
// determinant is one, so the product can be performed without a clean
// field word for either component. At zero, use the identity.
void projective_scale(const Vec &left, const Vec &right, const Vec &scale, const Vec &borrow,
                      const Vec *second_left = nullptr, const Vec *second_right = nullptr) {
    const auto reciprocal = word(72);
    const auto inverse_work = range(876, 9);
    const auto root_map = basis_image(2048);
    constexpr int scale_zero = 888;
    const auto setup = tape.size();
    inverse12(scale, reciprocal, inverse_work);
    eqword(scale, 0, scale_zero, borrow, false);
    cx(scale_zero, reciprocal[0]);
    const auto ready = tape.size();
    auto apply = [&](const Vec &lo, const Vec &hi) {
        const auto add_right = [&]() {
            bilinear(hi, identity, scale, root_map, lo);
            for (int j = 0; j < field_width; ++j) cc(scale_zero, hi[j], lo[j]);
        };
        add_right();
        bilinear(lo, identity, reciprocal, root_map, hi);
        add_right();
        swap_value(lo, hi);
    };
    apply(left,right);
    if (second_left) apply(*second_left,*second_right);
    undo(setup, ready);
}

void anchor_continuation(int a, int b, bool for_phase = false) {
    const auto at_a = word(1), at_b = word(0);
    const auto den_a = word(70), den_b = word(71);
    add_constant_product(at_b, at_a, b);
    scale_constant(at_b, a ^ b);
    add_linear(at_a, at_b, identity);
    x(den_a[0]);
    x(den_b[0]);
    for (int j = 0; j < 34; ++j) {
        const auto gamma = word(2 + 2 * j), alpha = word(3 + 2 * j);
        if (share_projected_intermediates)
            projective_scale(at_a,den_a,gamma,alpha,&at_b,&den_b);
        auto advance = [&](const Vec &numerator, const Vec &denominator, int point) {
            if (!share_projected_intermediates) projective_scale(numerator, denominator, gamma, alpha);
            bilinear(alpha, identity, numerator, identity, denominator);
            add_constant_product(numerator, denominator, point);
            swap_value(numerator, denominator);
        };
        advance(at_a, den_a, a);
        advance(at_b, den_b, b);
    }
    // Use a shared projective scale sqrt(n_a*n_b) on both reciprocal
    // endpoint values. Return U/(Q*x + V) as (U,Q,V) on words (72,71,70).
    projective_scale(den_a, den_b, at_a, word(2));
    projective_scale(den_b, den_a, at_b, word(2));
    add_linear(den_a, den_b, identity);
    scale_constant(den_a, a ^ b);
    add_constant_product(den_b, den_a, a);
    const auto numerator = word(72);
    const auto root_map = basis_image(2048);
    if (for_phase) {
        const auto last = word(68);
        eqword(last, 0, 888, word(2), false);
        x(888);
        const auto begin = tape.size();
        bilinear(at_a, root_map, at_b, root_map, numerator);
        control_products(begin, 888, word(2));
        x(888);
        eqword(last, 0, 888, word(2), false);
    } else {
        bilinear(at_a, root_map, at_b, root_map, numerator);
    }
    scale_constant(numerator, a ^ b);
}

} // namespace

int main(int argc, char **argv) try {
    if (argc != 5 && argc != 6)
        throw runtime_error("usage: projected_cf OUTPUT ANCHOR_IDX_A ANCHOR_IDX_B PAIRS [--continue]");
    const int a = stoi(argv[2]), b = stoi(argv[3]), pairs = stoi(argv[4]);
    if (a < 0 || b < 0 || a >= 4095 || b >= 4095 || a == b || pairs < 1 || pairs > 34)
        throw runtime_error("invalid anchors or pair count");
    const bool continuation = argc == 6;
    if (continuation && (pairs != 34 || string(argv[5]) != "--continue"))
        throw runtime_error("continuation requires all 34 pairs");
    const int point_a = pw(2, a), point_b = pw(2, b);
    project(point_a, point_b);
    for (int j = 0; j < pairs; ++j) {
        normalise(2 + 2 * j);
        invert_series(2 + 2 * j);
    }
    if (continuation) anchor_continuation(point_a, point_b);
    else {
        // The neutral pair declares the same 889-wire ABI for the forward
        // transform by itself.
        x(888);
        x(888);
    }
    write_kmb(tape, argv[1]);
    return 0;
} catch (const exception &error) {
    cerr << error.what() << '\n';
    return 1;
}
