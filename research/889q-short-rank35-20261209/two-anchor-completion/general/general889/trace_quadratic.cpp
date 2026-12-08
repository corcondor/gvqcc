// SPDX-License-Identifier: Apache-2.0
// Linear leaves of trace splitting. Input: the live coefficients of
// X^2 + aX + b. Output: both field roots on the next two words.
#include "inverse12.hpp"

namespace {

// z^2+z has kernel {0,1}. Taking the representative with a clear low
// bit gives a bijection onto the trace-zero hyperplane.
Vec artin_schreier_section() {
    Vec section(4096, -1);
    for (int z = 0; z < 4096; z += 2) {
        const int image = mul(z, z) ^ z;
        if (section[image] != -1) throw logic_error("noninjective section");
        section[image] = z;
    }
    const int complement = int(find(section.begin(), section.end(), -1) - section.begin());
    Vec columns(12);
    for (int bit = 0; bit < 12; ++bit) {
        const int basis = 1 << bit;
        columns[bit] = section[basis] >= 0 ? section[basis] : section[basis ^ complement];
    }
    for (int value = 0; value < 4096; ++value) {
        if (section[value] < 0) continue;
        int z = 0;
        for (int bit = 0; bit < 12; ++bit)
            if ((value >> bit) & 1) z ^= columns[bit];
        if (z != section[value]) throw logic_error("section must be linear on the image");
    }
    return columns;
}

void roots() {
    const auto a = range(0, 12), b = range(12, 12);
    const auto first = range(24, 12), second = range(36, 12);
    const auto inverse = range(48, 12), rhs = range(60, 12), work = range(72, 9);
    const auto begin = tape.size();
    inverse12(a, inverse, work);
    bilinear(b, basis_image(1), inverse, basis_image(2), rhs);
    const auto ready = tape.size();
    bilinear(a, basis_image(1), rhs, artin_schreier_section(), first);
    for (int bit = 0; bit < 12; ++bit) {
        cx(first[bit], second[bit]);
        cx(a[bit], second[bit]);
    }
    undo(begin, ready);
}

} // namespace

int main(int argc, char **argv) try {
    if (argc != 2) throw runtime_error("usage: trace_quadratic OUTPUT.kmb");
    roots();
    // Match the public register layout and maximum wire id of the decoder.
    x(888);
    x(888);
    write_kmb(tape, argv[1]);
} catch (const exception &error) {
    cerr << error.what() << '\n';
    return 1;
}
