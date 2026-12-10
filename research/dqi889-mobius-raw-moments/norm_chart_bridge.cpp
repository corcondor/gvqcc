// SPDX-License-Identifier: Apache-2.0
// The reversible fraction kernel is from the pinned 000523bf reproduction.
#define main divisor_fraction_entry
#include "divisor_fraction.cpp"
#undef main
#include <filesystem>

namespace {
const Vec class_count = range(889, 6);
const int mask_parity = 991;
const Vec selected_amplitude = range(992, 12);
const Vec amplitude = range(1004, 12);
const Vec reciprocal_word = range(1016, 12);

Vec local_moment(int index) { return range(895 + 12*index, 12); }

// A physical KMB slice has the same nine column sizes as the quartic emitter.
// These slices have no measurements, so both opcode and operand columns can
// be reversed individually for the inverse.
void write_slice(const filesystem::path& path, bool reverse) {
    ofstream out(path, ios::binary);
    array<vector<U>, 8> operands;
    vector<uint8_t> opcodes;
    opcodes.reserve(tape.size());
    auto append = [&](const Gate& gate) {
        opcodes.push_back(gate.op);
        switch ((gate.op & 48) >> 4) {
        case 3:
            operands[0].push_back(gate.a);
            operands[1].push_back(gate.b);
            operands[2].push_back(gate.t);
            break;
        case 2:
            operands[3].push_back(gate.a);
            operands[4].push_back(gate.b);
            break;
        case 1:
            operands[5].push_back(gate.a);
            break;
        }
        assert(!(gate.op & 64)); // These slices contain no HMR or bit writes.
        if (gate.op & 128) operands[7].push_back(gate.condition);
    };
    if (reverse)
        for (auto it=tape.rbegin(); it!=tape.rend(); ++it) append(*it);
    else
        for (const auto& gate : tape) append(gate);
    scalar(out, L(opcodes.size()));
    for (const auto& plane : operands) scalar(out, L(plane.size()*sizeof(U)));
    out.write(reinterpret_cast<const char*>(opcodes.data()), opcodes.size());
    for (const auto& plane : operands)
        if (!plane.empty())
            out.write(reinterpret_cast<const char*>(plane.data()), plane.size()*sizeof(U));
    if (!out) throw runtime_error("failed to write " + path.string());
}

void store_reversible(const filesystem::path& directory, const string& name) {
    write_slice(directory/(name+".cols"), false);
    write_slice(directory/(name+"-inverse.cols"), true);
    tape.clear();
}

void arrange_moments() {
    Words wires;
    Vec order(70);
    for (int i=0; i<70; ++i) wires.push_back(word(i));
    for (int i=0; i<35; ++i) {
        order[2*i]=i;
        order[2*i+1]=35+i;
    }
    permute(wires, order);
    for (auto& gate : tape) gate={0x22,gate.b,gate.t};
}

void increment_on_root() {
    for (int bit=5; bit>0; --bit) {
        Vec controls{is_root};
        controls.insert(controls.end(),class_count.begin(),class_count.begin()+bit);
        mcx(controls, class_count[bit], range(876,4), true);
    }
    cx(is_root,class_count[0]);
}

void project_point(const Row& row, int position) {
    const int x_value = pw(2,position);
    const int z = pw(x_value,4094);
    const size_t start=tape.size();
    x(bank_a[0]);
    for (int j=0; j<35; ++j) {
        add_scaled(row.odd[j],bank_a,pw(z,j+1));
        add_scaled(row.even[j],bank_b,pw(z,j));
    }
    eqword(bank_a,0,is_root,subvec(bank_c,0,10),true);
    for (int j=0; j<35; j+=2)
        add_scaled(row.odd[j],bank_c,pw(z,j));
    inverse12(bank_c,reciprocal_word,range(876,9));
    add_product(bank_b,reciprocal_word,amplitude);
    for (int j=0; j<12; ++j) cc(is_root,amplitude[j],selected_amplitude[j]);
    const size_t projected=tape.size();
    for (int j=0; j<8; ++j)
        add_scaled(selected_amplitude,local_moment(j),pw(x_value,j+1));
    for (int j=0; j<12; ++j)
        cx_if(selected_amplitude[j],mask_parity,12*position+j);
    increment_on_root();
    undo(start,projected);
}

void apply_nonquartic_phase() {
    const int guard=992;
    eqword(class_count,4,guard,range(876,4),true);
    x(guard);
    tape.push_back({0x20,U(guard),U(mask_parity)});
    x(guard);
    eqword(class_count,4,guard,range(876,4),true);
}
}

int main(int argc,char** argv) try {
    if (argc!=3) throw runtime_error("usage: norm_chart_bridge DIRECTORY CLASS");
    const filesystem::path output=argv[1];
    const int klass=stoi(argv[2]);
    if (klass<0 || klass>=63) throw runtime_error("invalid norm class");
    filesystem::create_directories(output);
    share_rotations_and_norm=true;
    arrange_moments();
    store_reversible(output,"fraction-00");
    for (int i=0; i<35; ++i) {
        contract(Row(i));
        store_reversible(output, "fraction-"+to_string(10+i));
    }
    for (int i=34; i>=0; --i) {
        assemble(Row(i));
        store_reversible(output, "fraction-"+to_string(85-i));
    }
    const Row row(0);
    for (int j=0; j<65; ++j) project_point(row,klass+63*j);
    store_reversible(output,"project");
    apply_nonquartic_phase();
    write_slice(output/"nonquartic.cols",false);
} catch (const exception& error) {
    cerr << error.what() << '\n';
    return 1;
}
