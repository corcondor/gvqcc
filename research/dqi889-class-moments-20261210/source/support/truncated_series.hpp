// SPDX-License-Identifier: Apache-2.0
// In-place multiplication by a Frobenius power of a unit series.
// The caller supplies the GF(4096) gates from inverse12.hpp.
#pragma once

class TruncatedSeries {
    static constexpr int width = 12;
    using Matrix = vector<Vec>;

    int first;
    int length;
    Vec left;
    Vec right;
    const Vec identity = basis_image(1);

    Vec coefficient(int i) const { return range(width * (first + i), width); }

    static void add_linear(const Vec& a, const Vec& b, int scale, int frobenius = 1) {
        for (int i = 0; i < width; ++i) {
            const int image = mul(scale, pw(1 << i, frobenius));
            for (int j = 0; j < width; ++j)
                if ((image >> j) & 1) cx(a[i], b[j]);
        }
    }

    static void scale(const Vec& value, int factor) {
        Vec map(1 << width);
        for (int i = 0; i < width; ++i) map[1 << i] = mul(factor, 1 << i);
        linear_transform(value, map);
    }

    static void swap_words(const Vec& a, const Vec& b) {
        for (int i = 0; i < width; ++i) tape.push_back({34, U(a[i]), U(b[i])});
    }

    static Vec linear_product(const Vec& a, int term) {
        Vec result(a.size()+1);
        for (size_t i = 0; i < a.size(); ++i) {
            result[i] ^= mul(term, a[i]);
            result[i+1] ^= a[i];
        }
        return result;
    }

    static Matrix lagrange(int count) {
        Matrix result(count);
        for (int i = 0; i < count; ++i) {
            Vec numerator{1};
            int denominator = 1;
            for (int j = 0; j < count; ++j) {
                if (i == j) continue;
                numerator = linear_product(numerator, j);
                denominator = mul(denominator, i ^ j);
            }
            const int inverse = pw(denominator, 4094);
            for (int& c : numerator) c = mul(c, inverse);
            result[i] = std::move(numerator);
        }
        return result;
    }

    // Put the targets in the coordinates of the Vandermonde columns for
    // a block of interpolation points. Undo this change after accumulating
    // one product into each corresponding target.
    static void to_column_basis(const vector<Vec>& targets, int point) {
        const int n = int(targets.size());
        Matrix rows(n, Vec(n));
        for (int j = 0; j < n; ++j)
            for (int i = 0, v = 1; i < n; ++i, v = mul(v, point+j))
                rows[i][j] = v;
        for (int col = 0; col < n; ++col) {
            int pivot = col;
            while (pivot < n && !rows[pivot][col]) ++pivot;
            if (pivot == n) throw runtime_error("singular evaluation basis");
            if (pivot != col) {
                swap(rows[pivot], rows[col]);
                swap_words(targets[pivot], targets[col]);
            }
            if (rows[col][col] != 1) {
                const int inverse = pw(rows[col][col], 4094);
                for (int& c : rows[col]) c = mul(c, inverse);
                scale(targets[col], inverse);
            }
            for (int row = 0; row < n; ++row) {
                if (row == col || !rows[row][col]) continue;
                const int v = rows[row][col];
                for (int j = 0; j < n; ++j) rows[row][j] ^= mul(rows[col][j], v);
                add_linear(targets[col], targets[row], v);
            }
        }
    }

    void add_term(int target, int i, int j, int frobenius) const {
        const auto a = coefficient(i);
        const auto b = coefficient(j);
        const auto out = coefficient(target);
        if (!j) {
            // The constant coefficient is implicitly one. Its wire stores
            // the unnormalised leading coefficient for the Padé step.
            add_linear(a, out, 1, frobenius);
        } else if (i == j) {
            add_linear(a, left, 1);
            bilinear(left, basis_image(frobenius), b, identity, out);
            add_linear(a, left, 1);
        } else {
            bilinear(a, basis_image(frobenius), b, identity, out);
        }
    }

    void cross_band(int start, int end, int stride, int residue) const {
        const int low_count = (start+stride-1-residue)/stride;
        const int end_count = (end+stride-1-residue)/stride;
        const int outputs = end_count-low_count;
        if (low_count <= 0 || outputs <= 0) return;
        const int rank = low_count+outputs-1;
        const int direct_cost = outputs*(low_count-(residue==0));
        if (rank >= direct_cost) {
            for (int i = low_count; i < end_count; ++i)
                for (int k = 0; k < low_count; ++k)
                    add_term(residue+i*stride, i-k, residue+k*stride, stride);
            return;
        }

        // y[i] = sum_k B[k] C[i+low_count-k]. Transpose the product
        // of B in reverse order and a vector on the output coordinates.
        // This uses low_count+outputs-1 field products for the whole band.
        const auto interpolants = lagrange(rank);
        vector<Vec> targets;
        for (int i = low_count; i < end_count; ++i)
            targets.push_back(coefficient(residue+i*stride));
        for (int chunk = 0; chunk < rank; chunk += outputs) {
            const auto change = tape.size();
            to_column_basis(targets, chunk);
            const auto changed = tape.size();
            for (int point = chunk; point < min(rank, chunk+outputs); ++point) {
                const auto start_eval = tape.size();
                for (int k = 0; k < low_count; ++k) {
                    const int factor = pw(point, low_count-1-k);
                    const int source = residue+k*stride;
                    if (source) add_linear(coefficient(source), left, factor);
                    else for (int bit = 0; bit < width; ++bit)
                        if ((factor >> bit) & 1) x(left[bit]);
                }
                for (int j = 0; j < rank; ++j)
                    add_linear(coefficient(j+1), right, interpolants[point][j], stride);
                const auto evaluated = tape.size();
                bilinear(left, identity, right, identity, targets[point-chunk]);
                undo(start_eval, evaluated);
            }
            undo(change, changed);
        }
    }

    void multiply_frobenius(int stride) const {
        for (int end = length; end > stride;) {
            const int start = max(stride, (end+stride-1)/stride);
            // All coefficients of H^stride that can contribute are below
            // start. Update the within-band part high to low before the
            // cross-band product touches any target in that band.
            for (int i = end-1; i >= start; --i)
                for (int j = 1; i-stride*j >= start; ++j)
                    add_term(i, j, i-stride*j, stride);
            for (int residue = 0; residue < stride; ++residue)
                cross_band(start, end, stride, residue);
            end = start;
        }
    }

public:
    TruncatedSeries(int first_word, int words, Vec scratch_left, Vec scratch_right)
        : first(first_word), length(words), left(std::move(scratch_left)),
          right(std::move(scratch_right)) {
        if (first < 0 || length < 1 || length > 70 || first+length > 70 ||
            left.size() != width || right.size() != width)
            throw runtime_error("invalid truncated-series layout");
    }

    void invert_unit() const {
        // The constant coefficient is one. H^256 is therefore one
        // modulo z^length. (1+2)(1+4)(1+16) = 255.
        for (int stride : {2, 4, 16}) multiply_frobenius(stride);
    }
};
