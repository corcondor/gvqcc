// SPDX-License-Identifier: Apache-2.0
// Rank-34 completion on the first 34 systematic positions of f8108a0e.
#include "inverse12.hpp"

namespace {

constexpr U mask_bits = 4095 * 12;
constexpr U classical_temp = mask_bits;
constexpr U beta = classical_temp + 1;
constexpr U dual = beta + 840;
constexpr U classical_bits = dual + 840;
constexpr int chart_degree = 34;
constexpr int valid = 888;
constexpr int outside_word = 54;
constexpr int lookup_low = 696;
const Vec identity = basis_image(1);
const Vec address = range(840, 12);
const Vec spare = range(870, 18);

Vec word(int n) { return range(12 * n, 12); }
Vec residual(int n) { return word(chart_degree + n); }

void add_product(const Vec &first, const Vec &second, const Vec &out) {
    bilinear(first, identity, second, identity, out);
}

void add_linear(const Vec &in, const Vec &out, const Vec &columns) {
    for (int i = 0; i < 12; ++i)
        for (int j = 0; j < 12; ++j)
            if ((columns[i] >> j) & 1) cx(in[i], out[j]);
}

void add_scaled(const Vec &in, const Vec &out, int f) {
    Vec columns(12);
    for (int i = 0; i < 12; ++i) columns[i] = mul(f, 1 << i);
    add_linear(in, out, columns);
}

void clear_bit(U dest) { tape.push_back({64, 0, 0, dest}); }
void xor_bit(U dest, U from) { tape.push_back({194, 0, 0, dest, from}); }
void z_if(int q, U condition) { tape.push_back({144, U(q), 0, 0, condition}); }
void x_if(int q, U condition) { tape.push_back({145, U(q), 0, 0, condition}); }
void cx_if(int q, int dest, U condition) { tape.push_back({161, U(q), U(dest), 0, condition}); }
void phase(int a, int b, int dest) { tape.push_back({48, U(a), U(b), U(dest)}); }

int trace(int x) {
    int result = 0;
    for (int i = 0; i < 12; ++i) {
        result ^= x;
        x = mul(x, x);
    }
    assert(result == 0 || result == 1);
    return result;
}

int trace_dual(int x) {
    int result = 0;
    for (int i = 0; i < 12; ++i) result |= trace(mul(x, 1 << i)) << i;
    return result;
}

// The same inverse transposed Vandermonde map used by projection70.hpp.
auto projection_inverse() {
    array<array<int, 140>, 70> a{};
    for (int j = 0; j < 70; ++j) {
        for (int k = 0; k < 70; ++k) a[j][k] = pw(2, j * (k + 1) % 4095);
        a[j][70+j] = 1;
    }
    for (int i = 0; i < 70; ++i) {
        int pivot = i;
        while (pivot < 70 && !a[pivot][i]) ++pivot;
        assert(pivot < 70);
        swap(a[pivot], a[i]);
        const int inv = pw(a[i][i], 4094);
        for (int &v : a[i]) v = mul(v, inv);
        for (int row = 0; row < 70; ++row) {
            if (row == i || !a[row][i]) continue;
            const int f = a[row][i];
            for (int k = 0; k < 140; ++k) a[row][k] ^= mul(f, a[i][k]);
        }
    }
    return a;
}

void prepare_mask() {
    const auto m = projection_inverse();
    Vec inverse(4096, -1);
    for (int x = 0; x < 4096; ++x) {
        const int d = trace_dual(x);
        assert(inverse[d] == -1);
        inverse[d] = x;
    }
    for (int j = 0; j < 70; ++j) {
        for (int i = 0; i < 12; ++i) {
            const U dest = beta + 12 * j + i;
            clear_bit(dest);
            for (int r = 0; r < 70; ++r) {
                const int col = mul(m[j][70+r], 1 << i);
                for (int bit = 0; bit < 12; ++bit)
                    if ((col >> bit) & 1) xor_bit(dest, 12 * r + bit);
            }
            z_if(12 * j + i, dest);
        }
        for (int k = 0; k < 12; ++k) {
            const U dest = dual + 12 * j + k;
            clear_bit(dest);
            for (int i = 0; i < 12; ++i)
                if ((inverse[1 << i] >> k) & 1) xor_bit(dest, beta + 12 * j + i);
        }
    }
}

Vec erasure_locator(int degree = chart_degree) {
    Vec p{1};
    int root = 1;
    for (int i = 0; i < degree; ++i) {
        Vec product(p.size() + 1);
        for (size_t j = 0; j < p.size(); ++j) {
            product[j] ^= mul(root, p[j]);
            product[j+1] ^= p[j];
        }
        p = std::move(product);
        root = mul(root, 2);
    }
    return p;
}

void filter(const Vec &p) {
    assert(!p.empty() && p.size() <= 70 && p.back() == 1);
    const int degree = int(p.size())-1;
    for (int j = 69-degree; j >= 0; --j)
        for (int k = 0; k < degree; ++k)
            add_scaled(word(j + k), word(j+degree), p[k]);
}

void recover_address() {
    const Vec inv = range(852, 12), clean = range(864, 9);
    const size_t start = tape.size();
    inverse12(residual(0), inv, clean);
    const size_t end = tape.size();
    add_product(inv, residual(1), address);
    undo(start, end);
}

void certify() {
    for (int j = 35; j >= 2; --j)
        add_product(address, residual(j-1), residual(j));
    // 36 consecutive residual words certify a singleton after subtracting
    // it, even when the original weight is 35. Last 34 residuals must vanish.
    int first = 12 * (chart_degree + 2);
    for (int i = 0; i < 17; ++i) {
        const int count = 32 - i;
        const Vec controls = range(first, count);
        eqword(controls, 0, 852 + i, range(853+i, 35-i), true);
        first += count;
    }
    assert(first == 840);
    eqword(address, 0, 869, spare, true);
    x(869);
    mcx(range(852, 18), valid, spare, true);
}

struct Powers {
    array<Vec,8> baby;
    array<Vec,9> giant;
    Powers() {
        baby[1] = address;
        for (int k = 2; k <= 7; ++k) {
            baby[k] = word(34+k);
            if (k % 2 == 0) add_linear(baby[k/2], baby[k], basis_image(2));
            else add_product(baby[k-1], address, baby[k]);
        }
        giant[1] = word(42);
        add_linear(address, giant[1], basis_image(8));
        for (int k = 2; k <= 8; ++k) {
            giant[k] = word(41+k);
            if (k % 2 == 0) add_linear(giant[k/2], giant[k], basis_image(2));
            else add_product(giant[k-1], giant[1], giant[k]);
        }
    }
};

void add_public_multiple(const Vec &input, const Vec &output, U coefficient) {
    if (input.empty()) {
        for (int k = 0; k < 12; ++k) x_if(output[k], coefficient+k);
        return;
    }
    for (int j = 0; j < 12; ++j)
        for (int k = 0; k < 12; ++k) {
            const int col = mul(1 << j, 1 << k);
            for (int i = 0; i < 12; ++i)
                if ((col >> i) & 1) cx_if(input[j], output[i], coefficient+k);
        }
}

template<class Emit>
void evaluate_blocks(int length, const Powers &powers, const Vec &output, Emit emit) {
    const auto block = word(50);
    for (int j = 0; j < length; j += 8) {
        const size_t begin = tape.size();
        for (int k = 0; k < 8 && j+k < length; ++k) emit(j+k, powers.baby[k], block);
        const size_t end = tape.size();
        if (j) add_product(block, powers.giant[j/8], output);
        else add_scaled(block, output, 1);
        undo(begin, end);
    }
}

// The address lookup from f8108a0e, with the completed amplitude as operand.
void true_phase(const Vec &scaled_amplitude) {
    const size_t low_begin = tape.size();
    x(lookup_low);
    for (int bit = 0; bit < 6; ++bit)
        for (int value = 0; value < (1 << bit); ++value) {
            const int child = lookup_low + value + (1 << bit);
            cc(lookup_low+value, address[bit], child);
            cx(child, lookup_low+value);
        }
    const size_t low_end = tape.size();
    array<int, 4096> log{}, inverse{};
    for (int r = 1, j = 0; j < 4095; r = mul(r,2), ++j) {
        log[r] = j;
        inverse[r] = pw(r,4094);
    }
    const int lookup_bit = spare[6];
    auto visit = [&](auto &&self, int bit, int high, int parent) -> void {
        if (bit < 6) {
            for (int k = 0; k < 12; ++k) {
                const size_t begin = tape.size();
                for (int low = 0; low < 64; ++low) {
                    const int r = high + low;
                    if (!r) continue;
                    clear_bit(classical_temp);
                    const int column = mul(inverse[r], 1 << k);
                    for (int j = 0; j < 12; ++j)
                        if ((column >> j) & 1) xor_bit(classical_temp, 12 * log[r] + j);
                    cx_if(lookup_low+low, lookup_bit, classical_temp);
                }
                const size_t end = tape.size();
                phase(parent, scaled_amplitude[k], lookup_bit);
                for (size_t i = begin; i < end; ++i) {
                    const Gate gate = tape[i];
                    tape.push_back(gate);
                }
            }
            return;
        }
        const int child = spare[11-bit];
        cc(parent, address[bit], child);
        self(self, bit-1, high+(1<<bit), child);
        cx(parent, child);
        self(self, bit-1, high, child);
        cx(parent, child);
        cc(parent, address[bit], child);
    };
    visit(visit, 11, 0, valid);
    undo(low_begin, low_end);
}

void apply_completion() {
    const auto p = erasure_locator();
    const size_t before_filter = tape.size();
    filter(p);
    recover_address();
    certify();
    const size_t after_certificate = tape.size();

    // These wires are zero in a certified lane. Invalid lanes pass through
    // the exact inverse of this unitary calculation, and get no phase.
    const Powers powers;
    const auto lambda = word(51), inverse = word(52), amplitude = word(outside_word), h = word(55);
    evaluate_blocks(p.size(), powers, lambda, [&](int j, const Vec &power, const Vec &out) {
        if (power.empty()) {
            for (int i = 0; i < 12; ++i) if ((p[j] >> i) & 1) x(out[i]);
        } else add_scaled(power, out, p[j]);
    });
    inverse12(lambda, inverse, range(12 * 53,9));
    add_product(inverse, residual(0), amplitude);  // e*r
    evaluate_blocks(70, powers, h, [](int j, const Vec &power, const Vec &out) {
        add_public_multiple(power, out, dual+12*j);
    });
    Vec trace_map(4096);
    for (int j = 0; j < 4096; ++j) trace_map[j] = trace_dual(j);
    linear_transform(h, trace_map);
    const size_t after_arithmetic = tape.size();
    for (int k = 0; k < 12; ++k) phase(valid, amplitude[k], h[k]);
    true_phase(amplitude);
    undo(after_certificate, after_arithmetic);
    undo(before_filter, after_certificate);
}

void write_kernel(const char *path, U bit_count = classical_bits) {
    ofstream f(path, ios::binary);
    if (!f) throw runtime_error("cannot create KMB");
    const uint8_t magic[]{0xd7,0x50,0xc7,0xd5,0xc3,0x29,0xd3,0x26,0xe3,0xcc,0x9f,0x68,0x34,0xf2,0xb8,0xbf};
    f.write(reinterpret_cast<const char *>(magic), sizeof(magic));
    vector<uint8_t> codes;
    array<vector<U>,10> planes;
    for (const auto &gate : tape) {
        codes.push_back(gate.op);
        switch ((gate.op & 48) >> 4) {
        case 3:
            planes[2].push_back(gate.a); planes[3].push_back(gate.b); planes[4].push_back(gate.t);
            assert(gate.a != gate.b && gate.a != gate.t && gate.b != gate.t);
            break;
        case 2: planes[5].push_back(gate.a); planes[6].push_back(gate.b); assert(gate.a != gate.b); break;
        case 1: planes[7].push_back(gate.a); break;
        }
        if (gate.op & 64) planes[8].push_back(gate.t);
        if (gate.op & 128) planes[9].push_back(gate.condition);
    }
    for (U w : {2u, 889u, bit_count, 4165u}) scalar(f,w);
    for (L n : array<L,9>{codes.size(),planes[2].size(),planes[5].size(),planes[7].size(),planes[8].size(),planes[9].size(),0,0,0})
        scalar(f,n);
    for (U j = 0; j < 4165; ++j) {
        const bool q = j < 70;
        const U k = q ? j : j-70;
        const string name = (q ? "S" : "E") + to_string(k);
        scalar(f,L(0)); scalar(f,L(8+name.size()+12*sizeof(U)));
        scalar(f,U(name.size())); scalar(f,12u);
        f.write(name.data(),name.size());
        for (U i = 0; i < 12; ++i) scalar(f,(q ? 0x80000000u : 0u) + 12*k+i);
    }
    packet(f,1,codes);
    for (U s = 2; s <= 9; ++s) packet(f,s,planes[s]);
    packet(f,10,vector<U>{}); packet(f,11,vector<L>{0});
    f.close();
    if (!f) throw runtime_error("error writing chart kernel");
    cout << "{\"qubits\":889,\"classical_bits\":" << bit_count << ",\"instructions\":" << codes.size()
         << ",\"paid\":" << planes[2].size() << "}\n";
}
}  // namespace

#ifndef DQI_RANK34_LIBRARY
int main(int argc, char **argv) try {
    if (argc != 2) throw runtime_error("usage: rank34_tail OUTPUT.kmb");
    prepare_mask();
    apply_completion();
    for (U b = mask_bits; b < classical_bits; ++b) clear_bit(b);
    write_kernel(argv[1]);
    return 0;
} catch (const exception &error) {
    cerr << error.what() << '\n';
    return 1;
}
#endif
