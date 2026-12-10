// SPDX-License-Identifier: Apache-2.0
// Phase from the Witt signature and three moments of a size-seven coset.
#ifndef DQI_WITT_PHASE_LIBRARY
#define DQI_RANK34_LIBRARY
#include "../source/rank34_tail.cpp"
#undef DQI_RANK34_LIBRARY
#endif

namespace {
constexpr U parity_bit = mask_bits;
constexpr U hmr_bit = mask_bits+1;
using Coefficients = array<array<int,7>,3>;
using MaskFunction = array<Coefficients,64>;

array<unsigned,64> classify_signatures(bool linear_key = false) {
    array<unsigned,64> members;
    members.fill(128);
    for (unsigned chosen = 0; chosen < 128; ++chosen) {
        const unsigned count = popcount(chosen);
        if (count > 3) continue;
        int sum = 0, pairs = 0, cubes = 0;
        for (int j = 0; j < 7; ++j) if ((chosen >> j) & 1) {
            const int root = powerF(2,j,3);
            pairs ^= multiplyF(sum,root,3);
            sum ^= root;
            cubes ^= powerF(root,3,3);
        }
        if (count >= 2) pairs ^= multiplyF(sum,sum,3);
        const auto key = sum + 8*(linear_key ? cubes : pairs);
        if (members[key] != 128) throw logic_error("six-bit signature collided");
        members[key] = chosen;
    }
    return members;
}

// The inverse of [root_j^k] gives amplitudes as three linear forms.
Coefficients fit_amplitudes(unsigned members, int scale) {
    Coefficients coeff{};
    const auto active = select_bits(members,range(0,7));
    const int degree = active.size();
    array<array<int,6>,3> matrix{};
    for (int j = 0; j < degree; ++j) {
        const int root = mul(scale,pw(2,585*active[j]));
        for (int k = 0; k < degree; ++k) matrix[k][j] = pw(root,k);
        matrix[j][j+degree] = 1;
    }
    for (int j = 0; j < degree; ++j) {
        int pivot = j;
        while (pivot < degree && !matrix[pivot][j]) ++pivot;
        if (pivot == degree) throw logic_error("singular Vandermonde");
        swap(matrix[pivot],matrix[j]);
        const int inverse = pw(matrix[j][j],4094);
        for (int& value : matrix[j]) value = mul(value,inverse);
        for (int k = 0; k < degree; ++k) if (k != j) {
            const int factor = matrix[k][j];
            for (int l = 0; l < 2*degree; ++l) matrix[k][l] ^= mul(factor,matrix[j][l]);
        }
    }
    for (int j = 0; j < degree; ++j)
        for (int k = 0; k < degree; ++k) coeff[k][active[j]] = matrix[j][degree+k];
    return coeff;
}

struct PhaseInputs {
    Vec signature;
    int first_moment, parity, work;
    array<int,7> mask_positions;
    U mask_parity = parity_bit, erase_coin = hmr_bit;
};

void add_mask_contraction(const Coefficients& coefficients, const PhaseInputs& wires) {
    for (int k = 0; k < 3; ++k) {
        for (int bit = 0; bit < 12; ++bit) {
            clear_bit(wires.mask_parity);
            bool nonempty = false;
            for (int j = 0; j < 7; ++j) {
                const int mask = mul(1 << bit,coefficients[k][j]);
                for (int b = 0; b < 12; ++b) if ((mask >> b) & 1) {
                    xor_bit(wires.mask_parity,12*wires.mask_positions[j]+b);
                    nonempty = true;
                }
            }
            if (nonempty) cx_if(wires.first_moment+12*k+bit,wires.parity,wires.mask_parity);
        }
    }
}

void mobius(MaskFunction& terms) {
    for (int bit = 0; bit < 6; ++bit)
        for (int monomial = 0; monomial < 64; ++monomial) if ((monomial >> bit) & 1)
            for (int k = 0; k < 3; ++k)
                for (int j = 0; j < 7; ++j)
                    terms[monomial][k][j] ^= terms[monomial ^ (1 << bit)][k][j];
}

// Visit each Boolean monomial once, leaving its AND available to its children.
// At most four ANDs are live. Leaf phases use CCZ directly.
void emit_terms(const MaskFunction& terms, const PhaseInputs& wires,
                int monomial, int next, int flag, int scratch) {
    const auto& term = terms[monomial];
    if (term != Coefficients{}) {
        add_mask_contraction(term,wires);
        if (flag < 0) tape.push_back({16,U(wires.parity)});
        else tape.push_back({32,U(flag),U(wires.parity)});
        add_mask_contraction(term,wires);
    }
    for (int bit = next; bit < 6; ++bit) {
        const int child = monomial | (1 << bit);
        const int wire = wires.signature[bit];
        if (flag < 0) {
            emit_terms(terms,wires,child,bit+1,wire,scratch);
        } else if (bit == 5) {
            if (terms[child] != Coefficients{}) {
                add_mask_contraction(terms[child],wires);
                tape.push_back({48,U(flag),U(wire),U(wires.parity)});
                add_mask_contraction(terms[child],wires);
            }
        } else {
            cc(flag,wire,scratch);
            emit_terms(terms,wires,child,bit+1,scratch,scratch+1);
            tape.push_back({80,U(scratch),0,wires.erase_coin});
            tape.push_back({160,U(flag),U(wire),0,wires.erase_coin});
        }
    }
}

// Public mask words occupy E0...E6, in the coset's generator order.
void emit_terminal(int exponent) {
    const int carry = 6, work_parity = 840;
    const auto table = classify_signatures();
    const int scale = pw(2,exponent);
    MaskFunction terms{};
    for (int i = 0; i < 64; ++i) terms[i] = fit_amplitudes(table[i],scale);
    mobius(terms);
    const auto twist_start = tape.size();
    for (int j = 0; j < 3; ++j) {
        const int squared = multiplyF(1 << j,1 << j,3);
        for (int k = 0; k < 3; ++k) if ((squared >> k) & 1) cc(j,carry,k+3);
    }
    const auto twist_end = tape.size();
    const PhaseInputs wires{range(0,6),12,work_parity,841,{0,1,2,3,4,5,6}};
    emit_terms(terms,wires,0,0,-1,wires.work);
    undo(twist_start,twist_end);
    clear_bit(hmr_bit);
    clear_bit(parity_bit);
}
}  // namespace

#ifndef DQI_WITT_PHASE_LIBRARY
int main(int argc, char** argv) try {
    if (argc != 3) throw runtime_error("usage: witt_terminal OUTPUT.kmb EXPONENT");
    const int exponent = stoi(argv[2]);
    if (exponent < 0 || exponent >= 585) throw runtime_error("expected a representative exponent below 585");
    emit_terminal(exponent);
    // The standalone wrapper uses the full decoder's wire-number layout.
    x(888);
    x(888);
    write_kernel(argv[1],hmr_bit+1);
} catch (const exception& error) {
    cerr << error.what() << '\n';
    return 1;
}
#endif
