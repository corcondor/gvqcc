// SPDX-License-Identifier: Apache-2.0
#include "support/inverse12.hpp"

struct Register {
    std::string name;
    Vec wires;
};

void write_fragment(const char *path, U width, const std::vector<Register> &regs) {
    std::ofstream file(path, std::ios::binary);
    if (!file) throw std::runtime_error("cannot open output KMB");
    const std::uint8_t magic[]{0xd7,0x50,0xc7,0xd5,0xc3,0x29,0xd3,0x26,0xe3,0xcc,0x9f,0x68,0x34,0xf2,0xb8,0xbf};
    file.write(reinterpret_cast<const char *>(magic), sizeof(magic));
    std::vector<std::uint8_t> codes;
    std::array<std::vector<U>, 8> planes;
    for (const auto &gate : tape) {
        codes.push_back(gate.op);
        switch (gate.op) {
        case 17: planes[5].push_back(gate.a); break;
        case 33:
            planes[3].push_back(gate.a);
            planes[4].push_back(gate.b);
            break;
        case 49:
            planes[0].push_back(gate.a);
            planes[1].push_back(gate.b);
            planes[2].push_back(gate.t);
            break;
        default: throw std::logic_error("unexpected opcode");
        }
    }
    for (U word : {2u, width, 0u, static_cast<U>(regs.size())}) scalar(file, word);
    const L paid = planes[0].size();
    for (L count : std::array<L, 9>{codes.size(), paid, planes[3].size(), planes[5].size(), 0, 0, 0, 0, 0})
        scalar(file, count);
    for (const auto &reg : regs) {
        scalar(file, L{0});
        scalar(file, L{8 + reg.name.size() + sizeof(U) * reg.wires.size()});
        scalar(file, static_cast<U>(reg.name.size()));
        scalar(file, static_cast<U>(reg.wires.size()));
        file.write(reg.name.data(), reg.name.size());
        for (U wire : reg.wires) {
            if (wire >= width) throw std::logic_error("wire outside the advertised width");
            scalar(file, 0x80000000u | wire);
        }
    }
    packet(file, 1, codes);
    for (U i = 0; i < planes.size(); ++i) packet(file, i + 2, planes[i]);
    packet(file, 10, std::vector<U>{});
    packet(file, 11, std::vector<L>{0});
    file.close();
    if (!file) throw std::runtime_error("writing the output KMB failed");
    std::cout << "{\"qubits\":" << width << ",\"gates\":" << tape.size() << ",\"paid\":" << paid << "}\n";
}

void project_two_anchors(int a, int b) {
    // Keep S1 and S2. Descending order reads the untouched input words.
    for (int j = 67; j >= 0; --j) {
        for (int bit = 0; bit < 12; ++bit) {
            const int product = mul(mul(a, b), 1 << bit);
            const int sum = mul(a ^ b, 1 << bit);
            for (int out = 0; out < 12; ++out) {
                if ((product >> out) & 1) cx(12 * j + bit, 12 * (j + 2) + out);
                if ((sum >> out) & 1) cx(12 * (j + 1) + bit, 12 * (j + 2) + out);
            }
        }
    }
}

void solve_boundary(bool normalised) {
    const Vec a = range(0,12), b = range(12,12), c = range(24,12), d = range(36,12);
    const Vec r = range(48,12), s = range(60,12), det = range(72,12);
    const Vec x_out = range(84,12), y_out = range(96,12), identity = basis_image(1);
    auto product = [&](const Vec &u, const Vec &v, const Vec &out) { bilinear(u, identity, v, identity, out); };
    product(a, d, det);
    product(b, c, det);
    auto x_num = [&](const Vec &out) { product(d, r, out); product(b, s, out); };
    auto y_num = [&](const Vec &out) { product(c, r, out); product(a, s, out); };
    if (!normalised) { x_num(x_out); y_num(y_out); return; }

    const Vec reciprocal = range(108,12), numerator = range(120,12), work = range(132,9);
    const size_t before_inverse = tape.size();
    inverse12(det, reciprocal, work);
    const size_t after_inverse = tape.size();
    const auto normalise = [&](auto emit, const Vec &result) {
        const size_t begin = tape.size();
        emit(numerator);
        const size_t end = tape.size();
        product(reciprocal, numerator, result);
        undo(begin, end);
    };
    normalise(x_num, x_out);
    normalise(y_num, y_out);
    undo(before_inverse, after_inverse);
}

int main(int argc, char **argv) try {
    if (argc >= 3 && string(argv[1]) == "projection") {
        if (argc != 5 && argc != 6) throw std::runtime_error("projection OUTPUT ANCHOR_A ANCHOR_B [--roundtrip]");
        const int a = stoi(argv[3]), b = stoi(argv[4]);
        if (a < 0 || a >= 4095 || b < 0 || b >= 4095 || a == b)
            throw std::runtime_error("invalid anchor indexes");
        project_two_anchors(pw(2,a), pw(2,b));
        if (argc == 6) {
            if (string(argv[5]) != "--roundtrip") throw std::runtime_error("unknown option");
            undo(0,tape.size());
        }
        std::vector<Register> regs;
        for (int j = 0; j < 70; ++j) regs.push_back({"S" + to_string(j),range(12*j,12)});
        write_fragment(argv[2], 840, regs);
        return 0;
    }
    if (argc == 3 && (string(argv[1]) == "projective" || string(argv[1]) == "normalised")) {
        const bool normalised = string(argv[1]) == "normalised";
        solve_boundary(normalised);
        std::vector<Register> regs;
        const std::array<std::string,9> names{"a","b","c","d","r","s","det","x","y"};
        for (U i = 0; i < names.size(); ++i) regs.push_back({names[i],range(12*i,12)});
        write_fragment(argv[2], normalised ? 141 : 108, regs);
        return 0;
    }
    throw std::runtime_error("usage: native (projection|projective|normalised) OUTPUT [anchor args]");
} catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
}
