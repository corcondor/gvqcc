// SPDX-License-Identifier: Apache-2.0
// Reuse the KMB serializer and reversible field arithmetic from the projection kit.
#define main projection_kit_main
#include "../completion/native.cpp"
#undef main

constexpr int width = 889;
constexpr int first_boundary_bit = 816;

Vec word(int index) { return range(12*index, 12); }

template <class F> void linear24(const Vec& wires, F image) {
    std::array<unsigned, 24> rows{};
    for (int bit = 0; bit < 24; ++bit) {
        const unsigned col = image(1u << bit);
        for (int out = 0; out < 24; ++out)
            rows[out] |= ((col >> out) & 1u) << bit;
    }
    std::vector<std::pair<int,int>> row_ops;
    auto add = [&](int source, int dest) {
        rows[dest] ^= rows[source];
        row_ops.emplace_back(source, dest);
    };
    for (int bit = 0; bit < 24; ++bit) {
        int pivot = bit;
        while (pivot < 24 && !(rows[pivot] & (1u << bit))) ++pivot;
        if (pivot == 24) throw std::logic_error("singular 24-bit transform");
        if (pivot != bit) { add(pivot,bit); add(bit,pivot); add(pivot,bit); }
        for (int row = 0; row < 24; ++row)
            if (row != bit && (rows[row] & (1u << bit))) add(bit,row);
    }
    for (auto it = row_ops.rbegin(); it != row_ops.rend(); ++it)
        cx(wires[it->first], wires[it->second]);
}

void seed_endpoints(int a, int b) {
    project_two_anchors(a,b);
    const int r = pw(a,4094), s = pw(b,4094);
    linear24(range(0,24),[=](unsigned raw) {
        const unsigned s0 = raw & 4095, s1 = raw >> 12;
        const unsigned tail = s1 ^ mul(a^b,s0);
        return (s0 ^ mul(r,tail)) | ((s0 ^ mul(s,tail)) << 12);
    });
    const int second_row_at_a = mul(r,r), second_row_at_b = mul(s,s);
    for (int bit = 0; bit < 12; ++bit) {
        if ((second_row_at_a >> bit) & 1) x(840+bit);
        if ((second_row_at_b >> bit) & 1) x(852+bit);
    }
}

void product_add(const Vec& a, const Vec& b, const Vec& target) {
    static const Vec identity = basis_image(1);
    bilinear(a,identity,b,identity,target);
}

void constant_add(const Vec& source, const Vec& dest, int scalar) {
    for (int bit = 0; bit < 12; ++bit) {
        const int output = mul(1 << bit,scalar);
        for (int j = 0; j < 12; ++j)
            if ((output >> j) & 1) cx(source[bit],dest[j]);
    }
}

void constant_scale(const Vec& word, int scalar) {
    std::vector<int> basis(1<<12);
    for (int b = 0; b < 12; ++b) basis[1<<b] = mul(1<<b,scalar);
    linear_transform(word,basis);
}

// The inverse recorded while reducing the public Vandermonde emits its map.
// Each row is a field word; field multiplication here has a constant factor.
void evaluate_in_place(const std::vector<Vec>& words) {
    const int n = static_cast<int>(words.size());
    std::vector<std::vector<int>> matrix(n,std::vector<int>(n));
    for (int i = 0; i < n; ++i) for (int j = 0, value = 1; j < n; ++j, value = mul(value,i))
        matrix[i][j] = value;
    struct Operation { int source, dest, factor; };
    std::vector<Operation> ops;
    for (int col = 0; col < n; ++col) {
        int pivot = col;
        while (pivot < n && !matrix[pivot][col]) ++pivot;
        if (pivot == n) throw std::logic_error("singular point set");
        if (pivot != col) {
            std::swap(matrix[pivot],matrix[col]);
            ops.push_back({pivot,col,-1});
        }
        const int value = matrix[col][col];
        if (value != 1) {
            const int reciprocal = pw(value,4094);
            for (auto& entry : matrix[col]) entry = mul(reciprocal,entry);
            ops.push_back({col,col,value});
        }
        for (int row = 0; row < n; ++row) {
            const int factor = matrix[row][col];
            if (row == col || !factor) continue;
            for (int j = col; j < n; ++j) matrix[row][j] ^= mul(factor,matrix[col][j]);
            ops.push_back({col,row,factor});
        }
    }
    for (auto it = ops.rbegin(); it != ops.rend(); ++it) {
        auto [source,dest,factor] = *it;
        if (factor == -1) {
            for (int j = 0; j < 12; ++j) {
                cx(words[source][j],words[dest][j]);
                cx(words[dest][j],words[source][j]);
                cx(words[source][j],words[dest][j]);
            }
        } else if (source == dest) constant_scale(words[dest],factor);
        else constant_add(words[source],words[dest],factor);
    }
}

void linear_polynomial_update(const std::vector<Vec>& source, const std::vector<Vec>& target,
                              const Vec& alpha, const Vec& beta) {
    if (source.size() != 35 || target.size() != 35) throw std::logic_error("unexpected coefficient count");
    const size_t before = tape.size();
    evaluate_in_place(source);
    evaluate_in_place(target);
    const size_t after = tape.size();
    for (int i = 0; i < 35; ++i) {
        constant_add(beta,alpha,i);
        product_add(alpha,source[i],target[i]);
        constant_add(beta,alpha,i);
    }
    undo(before,after);
}

void combine_polynomials(const Vec& alpha, const Vec& beta, bool interpolate) {
    if (!interpolate) {
        for (int j = 2; j <= 35; ++j) {
            const Vec target = word(34 + j-2);
            if (j <= 34) product_add(alpha,word(j-1),target);
            product_add(beta,word(j-2),target);
        }
        product_add(alpha,word(0),beta);
        return;
    }
    // Encode ((Q0+1)/z) and Q1/z, multiply the first by alpha+beta*z,
    // and update the second. Its constant term is the only extra output.
    std::vector<Vec> source, target{word(72)};
    for (int i = 0; i < 34; ++i) {
        source.push_back(word(i));
        target.push_back(word(34+i));
    }
    source.push_back(word(73));
    linear_polynomial_update(source,target,alpha,beta);
    for (int bit = 0; bit < 12; ++bit) cx(target[0][bit],beta[bit]);
    product_add(alpha,source[0],target[0]);
}

// Permutation of numerator for every denominator, including zero.
// The zero test and reciprocal workspace are returned to zero.
void divide_in_place(const Vec& numerator, const Vec& denominator, bool allow_zero) {
    const Vec reciprocal = range(864,12), scratch = range(876,12);
    const Vec inverse_work = subvec(scratch,0,9);
    const Vec zero_work = subvec(scratch,0,10);
    constexpr int zero = 888;
    if (allow_zero) {
        eqword(denominator,0,zero,zero_work,true);
        cx(zero,denominator[0]);
    }
    const size_t before = tape.size();
    inverse12(denominator,reciprocal,inverse_work);
    const size_t after = tape.size();
    product_add(numerator,reciprocal,scratch);
    product_add(scratch,denominator,numerator);
    for (int i = 0; i < 12; ++i) { cx(scratch[i],numerator[i]); cx(numerator[i],scratch[i]); }
    undo(before,after);
    if (allow_zero) {
        cx(zero,denominator[0]);
        eqword(denominator,0,zero,zero_work,true);
    }
}

void endpoint_coordinates(const Vec& alpha,const Vec& beta,int a,int b,bool allow_zero) {
    divide_in_place(alpha,word(68),allow_zero);
    divide_in_place(beta,word(69),allow_zero);
    const int r = pw(a,4094), s = pw(b,4094), inv_diff = pw(r^s,4094);
    linear24(range(first_boundary_bit+24,24),[=](unsigned columns) {
        const unsigned left = columns & 4095, right = columns >> 12;
        const unsigned slope = mul(left^right,inv_diff);
        return (left^mul(r,slope)) | (slope << 12);
    });
}

// Rank-34 normalized BM row Q0 and shifted row Q1 have Q0(0)=1,
// Q1(0)=Q1'(0)=0. Denote their boundary columns by (u,v) and (w,t).
// When u*v is nonzero this returns the projective locator in the Q1 layout:
// Q1 + alpha*Q0 + beta*z*Q0 with (alpha+r*beta, alpha+s*beta)=(w/u,t/v).
// The u,v words and Q0 stay live. If u or v is zero the consumer uses them
// to select Q0 or Q0*(1+anchor*z) with the nonzero endpoint's anchor instead.
void complete_rank34(int a, int b, bool interpolate) {
    const Vec alpha = word(70), beta = word(71);
    endpoint_coordinates(alpha,beta,a,b,true);
    combine_polynomials(alpha,beta,interpolate);
}

// If the normalized row already has degree 35, the shifted backup has
// degree 34 and vanishes at zero. Its linear coefficient is a single bit:
// zero for lag > 1, otherwise the pre-shift constant 1. Uniqueness of the
// raw degree-35 solution requires both backup endpoint values to be nonzero.
void complete_dual_chart(int a,int b) {
    const Vec alpha = word(70), beta = word(71);
    endpoint_coordinates(alpha,beta,a,b,false);
    std::vector<Vec> source{word(73)}, target;
    for (int i = 0; i < 33; ++i) source.push_back(word(i));
    source.push_back(word(72));
    for (int i = 33; i < 68; ++i) target.push_back(word(i));
    cx(888,source[0][0]);
    linear_polynomial_update(source,target,alpha,beta);
    cx(888,source[0][0]);
}

void append_two_anchors(int a,int b) {
    const int sum = a^b, product = mul(a,b);
    for (int j = 35; j >= 1; --j) {
        const Vec target = word(j-1);
        if (j >= 2 && j <= 34) constant_add(word(j-2),target,sum);
        if (j >= 3) constant_add(word(j-3),target,product);
        const int bias = j == 1 ? sum : (j == 2 ? product : 0);
        for (int bit = 0; bit < 12; ++bit) if (bias & (1<<bit)) x(target[bit]);
    }
}

int main(int argc, char** argv) try {
    if (argc != 5 && argc != 6) throw std::runtime_error("(seed|lift|lift-direct|dual|two-anchor) FILE ANCHOR_A ANCHOR_B [--roundtrip]");
    const int a = stoi(argv[3]), b = stoi(argv[4]);
    if (a < 0 || a >= 4095 || b < 0 || b >= 4095 || a == b)
        throw std::runtime_error("invalid anchor indexes");
    const string mode = argv[1];
    if (mode == "seed") seed_endpoints(pw(2,a),pw(2,b));
    else if (mode == "lift" || mode == "lift-direct") complete_rank34(pw(2,a),pw(2,b),mode == "lift");
    else if (mode == "dual") complete_dual_chart(pw(2,a),pw(2,b));
    else if (mode == "two-anchor") append_two_anchors(pw(2,a),pw(2,b));
    else throw std::runtime_error("unknown mode");
    if (argc == 6) {
        if (string(argv[5]) != "--roundtrip") throw std::runtime_error("unknown option");
        undo(0,tape.size());
    }
    std::vector<Register> regs;
    for (int j = 0; j < (mode == "two-anchor" ? 35 : 72); ++j) regs.push_back({"W"+to_string(j),word(j)});
    if (mode == "dual") regs.push_back({"LagOne",range(888,1)});
    const U actual_width = mode == "seed" ? 864 : (mode == "two-anchor" ? 420 : width);
    write_fragment(argv[2],actual_width,regs);
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
