// SPDX-License-Identifier: Apache-2.0
// Same cyclic cosets as 000523bf, with X-basis erasure of root tests
// and of the product used in the phase. Emit one KMB plane at a time.
#define main standard_divisor_main
#include "../source/divisor_fraction.cpp"
#undef main
#ifdef _WIN32
#include <fcntl.h>
#endif

namespace {
constexpr U debt = mask_bits + 1;
constexpr U decision = debt + 12;
constexpr U bit_count = decision + 1;

void hmr(int wire, U destination) { tape.push_back({80, U(wire), 0, destination}); }
void conditioned_cz(int a, int b, U bit) { tape.push_back({160, U(a), U(b), 0, bit}); }

// The target of each measured AND is clean on entry. Delete the chain
// backwards with CZ corrections while its controls are still available.
void build_prefix(const Vec& literals, const Vec& work) {
    cc(literals[0], literals[1], work[0]);
    for (int j = 1; j < 10; ++j) cc(work[j-1], literals[j+1], work[j]);
}

void erase_prefix(const Vec& literals, const Vec& work) {
    for (int j = 9; j >= 0; --j) {
        hmr(work[j], debt);
        conditioned_cz(j ? work[j-1] : literals[0], literals[j+1], debt);
    }
}

void root_flag(bool erase) {
    const Vec work = subvec(bank_c, 0, 10);
    if (erase) {
        hmr(is_root, decision);
        tape.push_back({129, 0, 0, 0, decision});
    }
    for (int bit : bank_a) x(bit);
    build_prefix(bank_a, work);
    if (erase) tape.push_back({32, U(work.back()), U(bank_a.back())});
    else cc(work.back(), bank_a.back(), is_root);
    erase_prefix(bank_a, work);
    for (int bit : bank_a) x(bit);
    if (erase) tape.push_back({1});
}

void erase_product(const Vec& a, const Vec& b, const Vec& product) {
    for (int i = 0; i < 12; ++i) hmr(product[i], debt+i);
    for (const auto& term : product_terms) {
        const auto left = select_bits(term[0], a), right = select_bits(term[1], b);
        clear_bit(mask_bits);
        for (int i = 0; i < 12; ++i)
            if ((term[2] >> i) & 1) xor_bit(mask_bits, debt+i);
        const auto first = tape.size();
        for (size_t j = 1; j < left.size(); ++j) cx(left[j], left[0]);
        for (size_t j = 1; j < right.size(); ++j) cx(right[j], right[0]);
        const auto ready = tape.size();
        conditioned_cz(left.front(), right.front(), mask_bits);
        undo(first, ready);
    }
}

void residue_hmr(const Row& row, int exponent) {
    const int root = pw(2, exponent);
    const auto locator = [&] {
        x(bank_a[0]);
        add_scaled(row.odd[0], bank_a, root);
        add_scaled(row.odd[1], bank_a, mul(root, root));
    };
    locator();
    root_flag(false);
    locator();  // The locator XOR is its own inverse.

    const auto body = tape.size();
    add_scaled(row.even[0], bank_b, 1);
    add_scaled(row.odd[0], bank_c, 1);
    static const Tower field = tower(12);
    const Vec normal = range(876,6), work = range(882,3);
    const Vec lower = subvec(bank_c,0,6), upper = subvec(bank_c,6,6);
    linear_transform(bank_c,field.to);
    anf(lower,normal,{},1,[](int value) {return multiplyF(value,value,6);});
    anf(upper,normal,{},1,[&](int value) {return multiplyF(field.delta,multiplyF(value,value,6),6);});
    smul(lower,upper,normal,t6);
    inplace_inverse64(normal,work);
    for (int i = 0; i < 6; ++i) cx(upper[i],lower[i]);
    linear_transform(bank_c,field.from);
    const auto ready = tape.size();
    add_product(bank_c,bank_b,bank_a);
    linear_transform(bank_a,field.to);
    const int position = (4095-exponent)%4095;
    for (int half = 0; half < 2; ++half)
        add_mask_phase(position,subvec(bank_a,6*half,6),normal,t6,
                       [&](int value) {return field.from[value << (6*half)];});
    linear_transform(bank_a,field.from);
    erase_product(bank_c, bank_b, bank_a);
    undo(body,ready);
    locator();
    root_flag(true);
    locator();
}

using Geometry = array<uint64_t, 10>;

struct Plane {
    int which;
    Geometry lengths{};
    vector<char> buffer;

    explicit Plane(int number): which(number) { buffer.reserve(1 << 20); }
    void flush() {
        if (!buffer.empty()) {
            cout.write(buffer.data(), buffer.size());
            if (!cout) throw runtime_error("cannot write the requested KMB plane");
            buffer.clear();
        }
    }
    template <class T> void emit(int plane, T entry) {
        if (!which) lengths[plane] += sizeof(T);
        else if (which == plane) {
            const auto* data = reinterpret_cast<const char*>(&entry);
            buffer.insert(buffer.end(), data, data+sizeof(T));
            if (buffer.size() >= (1 << 20)) flush();
        }
    }
    void gate(const Gate& g) {
        emit(1,g.op);
        const int arity = (g.op >> 4) & 3;
        if (arity == 3) {
            emit(2,g.a);
            emit(3,g.b);
            emit(4,g.t);
        } else if (arity == 2) {
            emit(5,g.a);
            emit(6,g.b);
        } else if (arity == 1) emit(7,g.a);
        if (g.op & 64) emit(8,g.t);
        if (g.op & 128) emit(9,g.condition);
    }
    void write_tape(bool reverse = false) {
        if (reverse) for (auto p = tape.rbegin(); p != tape.rend(); ++p) gate(*p);
        else for (const auto& g : tape) gate(g);
        tape.clear();
    }
};

void orbit(Plane& plane, const Row& row, int depth, int size, int offset, int nwords, int dwords) {
    if (size == 1) {
        residue_hmr(row,offset);
        plane.write_tape();
        return;
    }
    constexpr array<int,5> factors{13,7,5,3,3};
    const int child = size/factors[depth];
    for (int k = 0; k < factors[depth]; ++k) {
        const int next = offset + k*(4095/size);
        const int c = pw(2,(child*next)%4095), c2 = mul(c,c);
        for (int j = child; j < nwords; ++j)
            add_scaled(row.even[j],row.even[j%child],pw(c,j/child));
        for (int j = 2*child; j < dwords; ++j)
            add_scaled(row.odd[j],row.odd[j%(2*child)],pw(c2,j/(2*child)));
        Tape fold;
        fold.swap(tape);
        for (const auto& gate : fold) plane.gate(gate);
        orbit(plane,row,depth+1,child,next,min(nwords,child),min(dwords,2*child));
        for (auto it = fold.rbegin(); it != fold.rend(); ++it) plane.gate(*it);
    }
}

void shuffle(Plane& plane) {
    Vec order(70);
    Words wires;
    for (int i = 0; i < 35; ++i) order[2*i] = i, order[2*i+1] = 35+i;
    for (int i = 0; i < 70; ++i) wires.push_back(word(i));
    permute(wires, order);
    for (auto& gate : tape) gate = {34,gate.b,gate.t};
    plane.gate({17,selected});
    plane.write_tape();
    plane.gate({17,selected});
}

template<class Phase>
void walk(Plane& plane, Phase phase) {
    shuffle(plane);
    for (int i = 0; i < 35; ++i) {
        contract(Row(i));
        plane.write_tape();
    }
    for (int i = 34; i >= 0; --i) {
        assemble(Row(i));
        plane.write_tape();
    }
    phase(plane, Row(0));
    for (int i = 0; i < 35; ++i) {
        assemble(Row(i));
        plane.write_tape(true);
    }
    for (int i = 34; i >= 0; --i) {
        contract(Row(i));
        plane.write_tape(true);
    }
    // Recreate the exact reverse of the initial free permutation.
    Vec order(70);
    Words wires;
    for (int i = 0; i < 35; ++i) order[2*i] = i, order[2*i+1] = 35+i;
    for (int i = 0; i < 70; ++i) wires.push_back(word(i));
    permute(wires, order);
    for (auto& gate : tape) gate = {34,gate.b,gate.t};
    plane.gate({17,selected});
    plane.write_tape(true);
    plane.gate({17,selected});
}
}  // namespace

#ifndef DQI_RESIDUE_HMR_LIBRARY
int main(int argc, char** argv) try {
    if (argc != 2) throw runtime_error("usage: residue_hmr PLANE (0 prints the geometry)");
    const int number = stoi(argv[1]);
    if (number < 0 || number > 9) throw runtime_error("invalid KMB plane");
#ifdef _WIN32
    if (number) _setmode(_fileno(stdout), _O_BINARY);
#endif
    ios::sync_with_stdio(false);
    share_rotations_and_norm = true;
    Plane plane(number);
    walk(plane, [](Plane& output, const Row& row) { orbit(output, row, 0, 4095, 0, 35, 35); });
    for (U bit = mask_bits; bit < bit_count; ++bit) plane.gate({64,0,0,bit});
    plane.flush();
    if (!number) {
        cout << bit_count;
        for (int i = 1; i <= 9; ++i) cout << ' ' << plane.lengths[i];
        cout << '\n';
    }
} catch (const exception& error) {
    cerr << error.what() << '\n';
    return 1;
}
#endif
