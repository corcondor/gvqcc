// Independent, bit-sliced interpreter for the KMB v2 opcodes used here.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using U8 = std::uint8_t;
using U32 = std::uint32_t;
using U64 = std::uint64_t;

template<class T> T integer(std::istream& stream) {
    T result = 0;
    for (unsigned j = 0; j < sizeof(T); ++j) {
        const int c = stream.get();
        if (c < 0) throw std::runtime_error("truncated integer");
        result |= T(c) << (8 * j);
    }
    return result;
}

std::vector<U8> bytes(std::istream& stream, std::size_t n) {
    std::vector<U8> result(n);
    if (n && !stream.read(reinterpret_cast<char*>(result.data()), n))
        throw std::runtime_error("truncated byte stream");
    return result;
}

struct Gate {
    U32 a, b, c;
    U8 op;
};

struct Circuit {
    U32 q, b;
    U64 paid = 0;
    std::vector<Gate> gates;

    explicit Circuit(const char* path) {
        std::ifstream f(path, std::ios::binary);
        const std::vector<U8> magic{0xd7,0x50,0xc7,0xd5,0xc3,0x29,0xd3,0x26,
                                   0xe3,0xcc,0x9f,0x68,0x34,0xf2,0xb8,0xbf};
        if (bytes(f, 16) != magic || integer<U32>(f) != 2)
            throw std::runtime_error("invalid KMB v2 header");
        q = integer<U32>(f);
        b = integer<U32>(f);
        const auto registers = integer<U32>(f);
        const auto n = integer<U64>(f);
        std::array<U64, 8> counts{};
        for (auto& v : counts) v = integer<U64>(f);
        if (counts[5] || counts[6] || counts[7])
            throw std::runtime_error("unexpected angles or tags");
        std::array<std::vector<U32>, 11> col;
        std::vector<U8> ops;
        for (U32 i = 0; i < registers; ++i) {
            if (integer<U64>(f) != 0) throw std::runtime_error("register packet id mismatch");
            const auto len = integer<U64>(f);
            f.seekg(len, std::ios::cur);
        }
        for (unsigned kind = 1; kind < 12; ++kind) {
            if (integer<U64>(f) != kind) throw std::runtime_error("operation packet id mismatch");
            const auto len = integer<U64>(f);
            if (kind == 11) f.seekg(len, std::ios::cur);
            else if (kind == 1) ops = bytes(f, len);
            else {
                if (len % 4) throw std::runtime_error("invalid operand width");
                col[kind].reserve(len / 4);
                for (U64 j = 0; j < len / 4; ++j) col[kind].push_back(integer<U32>(f));
            }
        }
        if (f.peek() != EOF || ops.size() != n)
            throw std::runtime_error("operation count or trailing bytes");
        std::array<std::size_t, 11> cursor{};
        auto next = [&](int k) { return col[k].at(cursor[k]++); };
        gates.reserve(ops.size());
        for (auto op : ops) {
            Gate g{0, 0, 0, op};
            switch (op) {
                case 0x11:
                    g.a = next(7);
                    break;
                case 0xc2:
                    g.a = next(8);
                    g.b = next(9);
                    if (g.a >= b || g.b >= b || g.a == g.b)
                        throw std::runtime_error("invalid conditional classical XOR");
                    break;
                case 0x90:
                    g.a = next(7);
                    g.b = next(9);
                    if (g.b >= b) throw std::runtime_error("mask index out of range");
                    break;
                case 0xa0:
                    g.a = next(5);
                    g.b = next(6);
                    g.c = next(9);
                    if (g.b >= q || g.c >= b) throw std::runtime_error("CZ operand out of range");
                    break;
                case 0x21: case 0x22:
                    g.a = next(5);
                    g.b = next(6);
                    if (g.b >= q) throw std::runtime_error("wire index out of range");
                    break;
                case 0x31: case 0x32:
                    g.a = next(2);
                    g.b = next(3);
                    g.c = next(4);
                    if (g.b >= q || g.c >= q) throw std::runtime_error("wire index out of range");
                    ++paid;
                    break;
                default: throw std::runtime_error("unsupported opcode " + std::to_string(op));
            }
            if (op != 0xc2 && g.a >= q) throw std::runtime_error("wire index out of range");
            gates.push_back(g);
        }
        for (int k = 2; k < 11; ++k)
            if (cursor[k] != col[k].size()) throw std::runtime_error("unused operands");
    }

    U64 run(std::vector<U64>& qv, std::vector<U64>& bv, U64 live) const {
        U64 phase = 0;
        for (const auto& g : gates) {
            switch (g.op) {
                case 0x11: qv[g.a] ^= live; break;
                case 0x90: phase ^= qv[g.a] & bv[g.b]; break;
                case 0xa0: phase ^= qv[g.a] & qv[g.b] & bv[g.c]; break;
                case 0xc2: bv[g.a] ^= bv[g.b]; break;
                case 0x21: qv[g.b] ^= qv[g.a]; break;
                case 0x22: std::swap(qv[g.a], qv[g.b]); break;
                case 0x31: qv[g.c] ^= qv[g.a] & qv[g.b]; break;
                case 0x32: {
                    const U64 changed = qv[g.a] & (qv[g.b] ^ qv[g.c]);
                    qv[g.b] ^= changed;
                    qv[g.c] ^= changed;
                    break;
                }
            }
        }
        return phase;
    }
};

bool bit(const std::vector<U8>& v, U32 n) { return (v[n / 8] >> (n % 8)) & 1; }

int main(int argc, char** argv) {
    try {
        if (argc != 3) throw std::runtime_error("usage: replay circuit.kmb cases.bin");
        Circuit circuit(argv[1]);
        std::ifstream f(argv[2], std::ios::binary);
        const auto shots = integer<U32>(f), nq = integer<U32>(f), nb = integer<U32>(f);
        const auto split = integer<U32>(f);
        if (nq != circuit.q || nb != circuit.b || split > nq)
            throw std::runtime_error("fixture dimensions differ");
        const auto qw = (nq + 7) / 8, bw = (nb + 7) / 8;
        std::cout << "shot,data,workspace,phase,mask,paid\n";
        unsigned errors = 0;
        for (U32 start = 0; start < shots; start += 64) {
            const auto lanes = std::min<U32>(64, shots - start);
            std::vector<U64> q(nq), b(nb), expected(nq);
            U64 signs = 0;
            for (U32 lane = 0; lane < lanes; ++lane) {
                const auto input = bytes(f, qw), want = bytes(f, qw), mask = bytes(f, bw);
                for (U32 j = 0; j < nq; ++j) {
                    if (bit(input, j)) q[j] |= U64(1) << lane;
                    if (bit(want, j)) expected[j] |= U64(1) << lane;
                }
                for (U32 j = 0; j < nb; ++j)
                    if (bit(mask, j)) b[j] |= U64(1) << lane;
                const auto sign = integer<U8>(f);
                if (sign > 1) throw std::runtime_error("invalid expected phase");
                signs |= U64(sign) << lane;
            }
            const auto live = lanes == 64 ? ~U64(0) : (U64(1) << lanes) - 1;
            const auto before_b = b;
            const auto wrong_sign = circuit.run(q, b, live) ^ signs;
            U64 wrong_mask = 0;
            for (U32 j = 0; j < nb; ++j) wrong_mask |= before_b[j] ^ b[j];
            U64 wrong_data = 0, wrong_workspace = 0;
            for (U32 j = 0; j < nq; ++j)
                (j < split ? wrong_data : wrong_workspace) |= q[j] ^ expected[j];
            for (U32 lane = 0; lane < lanes; ++lane) {
                const auto d = (wrong_data >> lane) & 1, w = (wrong_workspace >> lane) & 1;
                const auto p = (wrong_sign >> lane) & 1;
                const auto m = (wrong_mask >> lane) & 1;
                errors += bool(d | w | p | m);
                std::cout << start+lane << ',' << d << ',' << w << ',' << p << ',' << m << ',' << circuit.paid << '\n';
            }
        }
        if (f.peek() != EOF) throw std::runtime_error("trailing fixture bytes");
        return errors != 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 2;
    }
}
