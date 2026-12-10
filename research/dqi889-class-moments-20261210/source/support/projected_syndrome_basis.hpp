// SPDX-License-Identifier: Apache-2.0
// The caller provides the fixed GF(4096) wire convention, constant
// multiplication and Clifford emitters from rank34_tail.cpp.
#pragma once

class ProjectedSyndromeBasis {
    static constexpr int moments = 70;
    using Matrix = array<array<int,moments>,moments>;

    struct RowOperation {
        enum Kind { exchange, scale, add } kind;
        int source;
        int target;
        int factor;
    };

    int degree;
    Vec second_filter;
    Matrix inverse{};
    vector<RowOperation> reduction;

    static void emit(const RowOperation& step, bool backward) {
        if (step.kind == RowOperation::exchange) {
            for (int i = 0; i < 12; ++i)
                tape.push_back({34, U(12*step.source+i), U(12*step.target+i)});
        } else if (step.kind == RowOperation::scale) {
            const int f = backward ? pw(step.factor,4094) : step.factor;
            Vec image(4096);
            for (int i = 0; i < 12; ++i)
                image[1 << i] = mul(f,1 << i);
            linear_transform(word(step.target),image);
        } else {
            add_scaled(word(step.source),word(step.target),step.factor);
        }
    }

public:
    ProjectedSyndromeBasis(const Vec& primary, const Vec& boundary)
        : degree(static_cast<int>(primary.size())-1), second_filter(boundary) {
        if (degree < 3 || degree > 9 || boundary.size() != primary.size() ||
            primary.back() != 1 || boundary.back() != 1)
            throw runtime_error("invalid weighted-syndrome filters");

        Matrix rows{};
        for (int j = 0; j < moments-degree; ++j)
            for (int k = 0; k <= degree; ++k)
                rows[degree+j][j+k] = primary[k];
        for (int j = 0; j < degree; ++j)
            for (int k = 0; k <= degree; ++k)
                rows[j][j+k] = boundary[k];

        // The top d rows are the residues Q*z^j modulo P. They are
        // independent precisely when gcd(P,Q)=1. The other rows span
        // P multiplied by every polynomial of degree below 70-d.
        for (int i = 0; i < moments; ++i) inverse[i][i] = 1;
        for (int c = 0; c < moments; ++c) {
            int pivot = c;
            while (pivot < moments && !rows[pivot][c]) ++pivot;
            if (pivot == moments) throw runtime_error("projected boundary lost rank");
            if (pivot != c) {
                swap(rows[pivot],rows[c]);
                swap(inverse[pivot],inverse[c]);
                reduction.push_back({RowOperation::exchange,pivot,c,0});
            }
            if (rows[c][c] != 1) {
                const int f = pw(rows[c][c],4094);
                for (int j = 0; j < moments; ++j) {
                    rows[c][j] = mul(rows[c][j],f);
                    inverse[c][j] = mul(inverse[c][j],f);
                }
                reduction.push_back({RowOperation::scale,c,c,f});
            }
            for (int row = 0; row < moments; ++row) {
                if (row == c || !rows[row][c]) continue;
                const int f = rows[row][c];
                for (int j = 0; j < moments; ++j) {
                    rows[row][j] ^= mul(rows[c][j],f);
                    inverse[row][j] ^= mul(inverse[c][j],f);
                }
                reduction.push_back({RowOperation::add,c,row,f});
            }
        }
    }

    void forward() const {
        for (auto step = reduction.rbegin(); step != reduction.rend(); ++step) emit(*step,true);
    }

    void reverse() const {
        for (const auto& step : reduction) emit(step,false);
    }

    // Add a Q-stream word to a disjoint temporary register. The on-demand
    // row never reads a discarded syndrome or allocates a second full stream.
    void add_boundary_word(int j, const Vec& temporary) const {
        if (j < 0 || j >= moments-degree || temporary.size() != 12)
            throw runtime_error("invalid boundary word");
        if (any_of(temporary.begin(),temporary.end(),[](int q){ return q < 840 || q >= 889; }))
            throw runtime_error("boundary temporary overlaps its input");
        for (int w = 0; w < moments; ++w) {
            int f = 0;
            for (int k = 0; k <= degree; ++k)
                f ^= mul(second_filter[k],inverse[j+k][w]);
            if (f) add_scaled(word(w),temporary,f);
        }
    }
};
