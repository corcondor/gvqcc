// SPDX-License-Identifier: Apache-2.0
// Include after phase_basis.cpp in the phase decoder.
#pragma once

#include <random>

namespace integer_locator {
constexpr std::array<int,4> moduli{9,5,7,13};

Poly remainder(Poly a, const Poly& b) {
    if (b.empty()) throw std::logic_error("polynomial division by zero");
    const Word inverse = gf.inv(b.back());
    while (a.size() >= b.size())
        add_scaled(a,b,gf.mul(a.back(),inverse),static_cast<int>(a.size()-b.size()));
    return a;
}

Poly quotient(Poly a, const Poly& b) {
    if (b.empty() || a.size() < b.size()) throw std::logic_error("invalid factor");
    Poly result(a.size()+1-b.size());
    const Word inverse = gf.inv(b.back());
    while (a.size() >= b.size()) {
        const auto shift = a.size()-b.size();
        const Word scale = gf.mul(a.back(),inverse);
        result[shift] = scale;
        add_scaled(a,b,scale,static_cast<int>(shift));
    }
    if (!a.empty()) throw std::logic_error("factor left a remainder");
    return result;
}

Poly gcd(Poly a, Poly b) {
    while (!b.empty()) {
        a = remainder(std::move(a),b);
        std::swap(a,b);
    }
    const Word inverse = gf.inv(a.back());
    for (auto& term : a) term = gf.mul(term,inverse);
    return a;
}

std::array<Word,12> random_basis(std::mt19937_64& rng) {
    std::array<Word,12> pivots{}, rows{};
    std::uniform_int_distribution<unsigned> words(0,order);
    unsigned rank = 0;
    while (rank != rows.size()) {
        const auto word = static_cast<Word>(words(rng));
        Word reduced = word;
        for (int bit = 11; bit >= 0; --bit) {
            if (!(reduced & (1 << bit))) continue;
            if (pivots[bit]) reduced ^= pivots[bit];
            else {
                pivots[bit] = reduced;
                rows[rank++] = word;
                break;
            }
        }
    }
    return rows;
}

Poly trace_mod(Word scale, const Poly& modulus) {
    Poly power{0,scale};
    Poly trace = power;
    for (int i = 1; i < 12; ++i) {
        Poly squared(2*power.size()-1);
        for (unsigned j = 0; j < power.size(); ++j) squared[2*j] = gf.mul(power[j],power[j]);
        power = remainder(std::move(squared),modulus);
        add_scaled(trace,power,1);
    }
    return trace;
}

Word field_power(Word base, int exponent) {
    Word result = 1;
    for (; exponent; exponent >>= 1, base = gf.mul(base,base))
        if (exponent & 1) result = gf.mul(result,base);
    return result;
}

int index_from_inverse_root(Word root) {
    if (!root) throw std::logic_error("zero cannot label a DQI position");
    int combined = 0;
    for (const int mod : moduli) {
        const int other = order/mod;
        const Word character = field_power(root,other);
        const Word step = gf.exp[order-other];
        Word trial = 1;
        int residue = 0;
        for (; residue < mod && trial != character; ++residue) trial = gf.mul(trial,step);
        if (residue == mod) throw std::logic_error("impossible multiplicative character");
        int inverse = 1;
        while ((inverse*other) % mod != 1) ++inverse;
        combined += residue*other*inverse;
    }
    const int position = combined % order;
    if (gf.exp[order-position] != root) throw std::logic_error("CRT reconstruction disagrees");
    return position;
}

void split(const Poly& factor, const std::array<Word,12>& basis, unsigned level,
           std::vector<int>& positions) {
    if (factor.size() == 1) return;
    if (factor.size() == 2) {
        positions.push_back(index_from_inverse_root(gf.mul(factor[0],gf.inv(factor[1]))));
        return;
    }
    if (level == basis.size()) throw std::logic_error("locator does not split at distinct field points");
    const auto left = gcd(factor,trace_mod(basis[level],factor));
    if (left.size() == 1 || left.size() == factor.size()) split(factor,basis,level+1,positions);
    else {
        split(left,basis,level+1,positions);
        split(quotient(factor,left),basis,level+1,positions);
    }
}

std::vector<int> classify(const Poly& locator, std::mt19937_64& rng) {
    std::vector<int> positions;
    split(locator,random_basis(rng),0,positions);
    if (positions.size()+1 != locator.size()) throw std::logic_error("incomplete factor classification");
    std::sort(positions.begin(),positions.end());
    if (std::adjacent_find(positions.begin(),positions.end()) != positions.end())
        throw std::logic_error("duplicate position");
    return positions;
}
}  // namespace integer_locator
