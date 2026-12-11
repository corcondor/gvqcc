// SPDX-License-Identifier: Apache-2.0
// The pinned packed Padﾃｩ arithmetic is reused via prepare_donor.py.
#define main archival_main
#include "divisor_fraction.cpp"
#undef main
#include "guarded_series.hpp"

namespace {

void toggle_index_ladder(const Row& row) {
    // The target is zero for an inactive row or if none of its even words is nonzero.
    // Otherwise it is the one-based index of the first nonzero even word.
    const size_t start = tape.size();
    const int prior = 875;
    x(prior);
    if (!row.previous.empty()) eqword(row.previous, 0, prior, row.borrow);
    const Vec zeros = range(840, row.size());
    for (int i = 0; i < row.size(); ++i)
        eqword(row.even[i], 0, zeros[i], row.borrow);
    const size_t prepare = tape.size();

    // The dirty ladder computes all prefix products with the same two passes.
    // For index k, exactly the prefix predicates at lengths 0..k-1 are true.
    // XOR their masks 1, 1^2, 2^3, ... . The final prefix cancels r for an
    // entirely zero row. The preceding active marker is the first control.
    cx(prior, rank_index.front());
    for (bool first : {true, false}) {
        const int first_borrow = row.borrow[0];
        const size_t ladder = tape.size();
        if (first) cc(prior, zeros.front(), first_borrow);
        Vec gates_to_reverse;
        if (first) gates_to_reverse.push_back(int(ladder));
        for (int k = 1; k <= row.size(); ++k) {
            const int borrow = row.borrow[k-1];
            if (k > 1) {
                gates_to_reverse.push_back(int(tape.size()));
                cc(row.borrow[k-2], zeros[k-1], borrow);
            }
            const unsigned delta = unsigned(k == row.size() ? k : k ^ (k+1));
            for (int bit : select_bits(delta, rank_index)) cx(borrow, bit);
        }
        for (auto it = gates_to_reverse.rbegin(); it != gates_to_reverse.rend(); ++it) {
            Gate gate = tape[*it];
            tape.push_back(gate);
        }
    }
    undo(start, prepare);
}

bool paid(uint8_t op) { return (op & 0x70) == 0x30; }

size_t paid_range(size_t from, size_t to) {
    size_t count = 0;
    for (size_t i = from; i < to; ++i) count += paid(tape[i].op);
    return count;
}

// Stream each field separately so the full legacy tapes remain practical
// on a workstation. The emitted register ABI is the competition S/E ABI.
void write_segment(const char* path, U classical_bits) {
    ofstream f(path, ios::binary);
    if (!f) throw runtime_error("cannot open output");
    const uint8_t magic[] = {0xd7,0x50,0xc7,0xd5,0xc3,0x29,0xd3,0x26,
                             0xe3,0xcc,0x9f,0x68,0x34,0xf2,0xb8,0xbf};
    f.write(reinterpret_cast<const char*>(magic), sizeof(magic));
    L arity[4]{};
    L bo = 0, condition = 0;
    for (Gate g : tape) {
        ++arity[(g.op & 48) >> 4];
        bo += !!(g.op & 64);
        condition += !!(g.op & 128);
    }
    for (U n : {2u,889u,classical_bits,4165u}) scalar(f,n);
    for (L n : array<L,9>{L(tape.size()),arity[3],arity[2],arity[1],bo,condition,0,0,0})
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
    const auto stream = [&]<class T>(U id, L n, auto include, auto value) {
        scalar(f,L(id)); scalar(f,n*sizeof(T));
        vector<T> buffer;
        buffer.reserve(1 << 18);
        for (Gate g : tape) if (include(g.op)) {
            buffer.push_back(T(value(g)));
            if (buffer.size() == buffer.capacity()) {
                f.write(reinterpret_cast<const char*>(buffer.data()),buffer.size()*sizeof(T));
                buffer.clear();
            }
        }
        if (!buffer.empty())
            f.write(reinterpret_cast<const char*>(buffer.data()),buffer.size()*sizeof(T));
    };
    const auto op3 = [](int op) { return (op&48)==48; };
    const auto op2 = [](int op) { return (op&48)==32; };
    const auto op1 = [](int op) { return (op&48)==16; };
    const auto a = [](Gate g) { return g.a; };
    const auto b = [](Gate g) { return g.b; };
    const auto t = [](Gate g) { return g.t; };
    stream.operator()<uint8_t>(1,tape.size(),[](int) {return true;},[](Gate g) {return g.op;});
    stream.operator()<U>(2,arity[3],op3,a);
    stream.operator()<U>(3,arity[3],op3,b);
    stream.operator()<U>(4,arity[3],op3,t);
    stream.operator()<U>(5,arity[2],op2,a);
    stream.operator()<U>(6,arity[2],op2,b);
    stream.operator()<U>(7,arity[1],op1,a);
    stream.operator()<U>(8,bo,[](int op) {return op&64;},t);
    stream.operator()<U>(9,condition,[](int op) {return op&128;},[](Gate g) {return g.condition;});
    packet(f,10,vector<U>{});
    packet(f,11,vector<L>{0});
    if (!f) throw runtime_error("error writing KMB");
}

} // namespace

int main(int argc, char** argv) try {
    if (argc < 2 || argc > 3) throw runtime_error("usage: extractor {upstream|ladder|rational|phase} [output.kmb]");
    const string mode(argv[1]);
    share_rotations_and_norm = true;
    use_ladder = mode != "upstream";
    use_block = mode == "rational";
    if (mode == "phase") {
        cosets(Row(0),0,4095,0,35,35);
        clear_bit(mask_bits);
    } else if (mode == "rational" || mode == "ladder" || mode == "upstream") {
        rational_function();
    } else throw runtime_error("invalid mode");
    cout << "{\"mode\":\"" << mode << "\",\"qubits\":889,\"instructions\":" << tape.size()
         << ",\"paid\":" << paid_range(0,tape.size())
         << ",\"contraction_paid\":" << paid_range(0,contracts_end)
         << ",\"assembly_paid\":" << (mode=="phase" ? 0 : paid_range(contracts_end,tape.size()))
         << "}" << endl;
    if (argc == 3) write_segment(argv[2], mode == "phase" ? 49141u : 49140u);
} catch (const exception& e) {
    cerr << e.what() << '\n';
    return 1;
}
