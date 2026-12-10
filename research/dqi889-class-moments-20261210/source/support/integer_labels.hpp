// SPDX-License-Identifier: Apache-2.0
// The caller provides the GF(4096) mul and pw operations.
#pragma once

inline int position_from_character(int word, bool inverse_root) {
    constexpr int order = 4095;
    int combined = 0;
    for (int modulus : {9,5,7,13}) {
        const int place = order/modulus;
        const int character = pw(word,place);
        const int step = pw(2,inverse_root ? order-place : place);
        int residue = 0, value = 1;
        for (; residue < modulus && value != character; ++residue) value = mul(value,step);
        assert(residue != modulus);
        int inverse = 1;
        while ((inverse*place) % modulus != 1) ++inverse;
        combined += residue*place*inverse;
    }
    return combined % order;
}
