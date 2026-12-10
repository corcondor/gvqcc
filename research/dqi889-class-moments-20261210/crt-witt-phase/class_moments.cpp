// SPDX-License-Identifier: Apache-2.0
// Reversible syndrome-to-phase splice using groups of seven field elements.
#define DQI_RESIDUE_HMR_LIBRARY
#include "residue_hmr.cpp"
#undef DQI_RESIDUE_HMR_LIBRARY
#define DQI_WITT_PHASE_LIBRARY
#include "witt_terminal.cpp"
#undef DQI_WITT_PHASE_LIBRARY

namespace {
constexpr int class_size = 7;
constexpr int class_step = 4095 / class_size;
constexpr int first_moment = 847, overflow = 883, parity = 884, phase_work = 885;
constexpr U moment_coins = bit_count;
constexpr U class_bits = moment_coins + 36;
const Vec members = range(840, class_size);
using FieldMatrix = array<array<int,class_size>,class_size>;
using Roots = array<int,class_size>;

void evaluate_words(const Words& words, const Roots& points) {
    struct Operation { int from, to, factor; };
    FieldMatrix matrix{};
    for (int i = 0; i < class_size; ++i)
        for (int j = 0; j < class_size; ++j) matrix[i][j] = pw(points[i], j);
    vector<Operation> reverse;
    for (int i = 0; i < class_size; ++i) {
        int pivot = i;
        while (pivot < class_size && !matrix[pivot][i]) ++pivot;
        if (pivot == class_size) throw logic_error("coset contains a repeated evaluation point");
        if (pivot != i) {
            swap(matrix[i], matrix[pivot]);
            reverse.push_back({i,pivot,0});
        }
        const int scale = matrix[i][i];
        if (scale != 1) {
            const int inv = pw(scale,4094);
            for (auto& value : matrix[i]) value = mul(value,inv);
            reverse.push_back({i,i,scale});
        }
        for (int j = 0; j < class_size; ++j) if (j != i && matrix[j][i]) {
            const int factor = matrix[j][i];
            for (int k = 0; k < class_size; ++k) matrix[j][k] ^= mul(factor,matrix[i][k]);
            reverse.push_back({i,j,factor});
        }
    }
    for (auto op = reverse.rbegin(); op != reverse.rend(); ++op) {
        const auto& from = words[op->from];
        const auto& to = words[op->to];
        if (!op->factor) {
            for (int bit = 0; bit != 12; ++bit) tape.push_back({34,U(from[bit]),U(to[bit])});
        } else if (op->from == op->to) {
            Vec columns(12);
            for (int bit = 0; bit != 12; ++bit) columns[bit] = mul(op->factor,1 << bit);
            Vec map(4096);
            for (int bit = 0; bit != 12; ++bit) map[1 << bit] = columns[bit];
            linear_transform(to,map);
        } else {
            add_scaled(from,to,op->factor);
        }
    }
}

// The even terms are recovered from (D(r)+1+rD'(r))/r^2. Thus
// evaluating N, D and D' does not need another polynomial-sized register.
void evaluate_class(const Words& n, const Words& locator, const Words& derivative,
                    const Roots& roots) {
    Roots squares{};
    for (int j = 0; j < class_size; ++j) squares[j] = mul(roots[j],roots[j]);
    evaluate_words(n,roots);
    evaluate_words(locator,squares);
    evaluate_words(derivative,squares);
    for (int j = 0; j < class_size; ++j) {
        Vec scale(4096);
        for (int bit = 0; bit != 12; ++bit) scale[1 << bit] = mul(squares[j],1 << bit);
        linear_transform(locator[j],scale);
        add_scaled(derivative[j],locator[j],roots[j]);
        x(locator[j][0]);
    }
}

void zero_flag(const Vec& value, int target, bool erase) {
    const Vec work = subvec(bank_c,0,10);
    if (erase) {
        hmr(target,decision);
        tape.push_back({129,0,0,0,decision});
    }
    for (const int q : value) x(q);
    build_prefix(value,work);
    if (erase) tape.push_back({32,U(work.back()),U(value.back())});
    else cc(work.back(),value.back(),target);
    erase_prefix(value,work);
    for (const int q : value) x(q);
    if (erase) tape.push_back({1});
}

// Multiply or divide in place. A zero derivative is replaced by 1 only
// for the duration of the map. True roots of the valid locator are simple.
void scale_residue(const Vec& numerator, const Vec& derivative, bool divide) {
    zero_flag(derivative,is_root,false);
    cx(is_root,derivative.front());
    const auto before_inverse = tape.size();
    inverse12(derivative,bank_a,range(876,9));
    const auto after_inverse = tape.size();
    const Vec& factor = divide ? bank_a : derivative;
    const Vec& inverse = divide ? derivative : bank_a;
    add_product(numerator,factor,bank_b);
    for (int bit = 0; bit < 12; ++bit) tape.push_back({34,U(numerator[bit]),U(bank_b[bit])});
    erase_product(numerator,inverse,bank_b);
    undo(before_inverse,after_inverse);
    cx(is_root,derivative.front());
    zero_flag(derivative,is_root,true);
}

void majority(int a, int b, int c, int target) {
    cx(a,b);
    cx(a,c);
    cx(a,target);
    cc(b,c,target);
    cx(a,c);
    cx(a,b);
}

void toggle_overflow() {
    const auto start = tape.size();
    const int left = phase_work, right = left+1, low_carry = right+1;
    majority(members[0],members[1],members[2],left);
    majority(members[3],members[4],members[5],right);
    for (int j : {1,2,4,5}) cx(members[j],members[3*(j/3)]);
    majority(members[0],members[3],members[6],low_carry);
    const auto ready = tape.size();
    majority(left,right,low_carry,overflow);
    undo(start,ready);
}

void add_complement_phase(const Words& amplitudes, const array<int,7>& positions) {
    const auto start = tape.size();
    for (int i = 0; i < class_size; ++i)
        for (int bit = 0; bit < 12; ++bit)
            cx_if(amplitudes[i][bit],parity,12*positions[i]+bit);
    const auto ready = tape.size();
    tape.push_back({32,U(overflow),U(parity)});
    undo(start,ready);
    for (const int wire : members) cx(overflow,wire);
}

// Rank-one products share the same AND in all three moments. X-basis
// erasure restores the moment bank with Clifford corrections only.
void class_moments(const Words& amplitudes, const Roots& points, bool erase) {
    if (erase)
        for (int i = 0; i < 36; ++i) hmr(first_moment+i,moment_coins+i);
    for (int j = 0; j < class_size; ++j) {
        for (int bit = 0; bit < 12; ++bit) {
            const int one = 1 << bit, moment = first_moment+bit;
            const int power[2] = {mul(one,points[j]),mul(one,mul(points[j],points[j]))};
            if (erase) {
                clear_bit(mask_bits);
                xor_bit(mask_bits,moment_coins+bit);
                for (int k = 0; k < 2; ++k)
                    for (int b = 0; b < 12; ++b)
                        if ((power[k] >> b) & 1) xor_bit(mask_bits,moment_coins+12*(k+1)+b);
                conditioned_cz(members[j],amplitudes[j][bit],mask_bits);
            } else {
                const auto start = tape.size();
                for (int k = 0; k < 2; ++k)
                    for (int b = 0; b < 12; ++b)
                        if ((power[k] >> b) & 1) cx(moment,first_moment+12*(k+1)+b);
                const auto ready = tape.size();
                cc(members[j],amplitudes[j][bit],moment);
                undo(start,ready);
            }
        }
    }
}

void class_phase(const Words& amplitudes, const Roots& points, int offset) {
    array<int,7> positions{};
    for (int j = 0; j < class_size; ++j) positions[j] = (4095-offset-class_step*j)%4095;
    toggle_overflow();
    add_complement_phase(amplitudes,positions);
    class_moments(amplitudes,points,false);

    // Relabel the Witt table with two power sums linear in the seven flags.
    // Their kernel is {0,1111111}; retain one flag as the seventh coordinate.
    Vec key(128);
    for (int j = 0; j < class_size; ++j) {
        const int root = powerF(2,j,3);
        key[1 << j] = root + 8*powerF(root,3,3) + (j == 6 ? 64 : 0);
    }
    const auto start = tape.size();
    linear_transform(members,key);
    const auto ready = tape.size();
    static const auto signatures = classify_signatures(true);
    MaskFunction terms{};
    for (int key = 0; key < 64; ++key) terms[key] = fit_amplitudes(signatures[key],points[0]);
    mobius(terms);
    const PhaseInputs wires{subvec(members,0,6),first_moment,parity,phase_work,positions};
    emit_terms(terms,wires,0,0,-1,phase_work);
    undo(start,ready);

    class_moments(amplitudes,points,true);
    for (const int wire : members) cx(overflow,wire);
    toggle_overflow();
}

void seven_residues(const Row& row, int offset) {
    Words n, locator, derivative;
    Roots points{};
    for (int j = 0; j < class_size; ++j) {
        n.push_back(row.even[j]);
        locator.push_back(row.odd[2*j+1]);
        derivative.push_back(row.odd[2*j]);
        points[j] = pw(2,offset+class_step*j);
    }
    const auto start = tape.size();
    evaluate_class(n,locator,derivative,points);
    const auto prepared = tape.size();
    for (int j = 0; j < class_size; ++j) scale_residue(n[j],derivative[j],true);
    for (int j = 0; j < class_size; ++j) zero_flag(locator[j],members[j],false);
    class_phase(n,points,offset);
    for (int j = 0; j < class_size; ++j) zero_flag(locator[j],members[j],true);
    for (int j = 0; j < class_size; ++j) scale_residue(n[j],derivative[j],false);
    undo(start,prepared);
}

void seven_cosets(Plane& plane, const Row& row, int depth, int size, int offset,
                  int nwords, int dwords) {
    if (size == class_size) {
        seven_residues(row,offset);
        plane.write_tape();
        return;
    }
    constexpr array<int,4> factors{13,5,3,3};
    const int child = size/factors[depth];
    for (int k = 0; k < factors[depth]; ++k) {
        const int next = offset+k*(4095/size);
        const int c = pw(2,child*next), c2 = mul(c,c);
        for (int j = child; j < nwords; ++j)
            add_scaled(row.even[j],row.even[j%child],pw(c,j/child));
        for (int j = 2*child; j < dwords; ++j)
            add_scaled(row.odd[j],row.odd[j%(2*child)],pw(c2,j/(2*child)));
        Tape fold;
        fold.swap(tape);
        for (const auto& gate : fold) plane.gate(gate);
        seven_cosets(plane,row,depth+1,child,next,min(nwords,child),min(dwords,2*child));
        for (auto gate = fold.rbegin(); gate != fold.rend(); ++gate) plane.gate(*gate);
    }
}

void profile_static_paid() {
    const auto paid = [] {
        return count_if(tape.begin(),tape.end(),[](const Gate& gate) {
            const auto op = gate.op & 127;
            return op == 48 || op == 49 || op == 50;
        });
    };
    const Row row(0);
    scale_residue(row.even[0],row.odd[0],true);
    scale_residue(row.even[0],row.odd[0],false);
    const auto per_point_scale = paid();
    tape.clear();
    zero_flag(row.odd[0],members[0],false);
    zero_flag(row.odd[0],members[0],true);
    const auto per_point_test = paid();
    tape.clear();
    Roots points{};
    for (int j = 0; j < class_size; ++j) points[j] = pw(2,class_step*j);
    const Words words(row.even.begin(),row.even.begin()+class_size);
    class_moments(words,points,false);
    class_moments(words,points,true);
    const auto per_class_moments = paid();
    tape.clear();
    class_phase(words,points,0);
    const auto per_class_phase = paid() - per_class_moments;
    tape.clear();

    // The per-point operations are independent of the representative.
    // The contraction scales the entire k-th column by a nonzero scalar,
    // preserving zero monomials and therefore the static phase count.
    Plane count(0);
    walk(count, [](Plane& output, const Row& r) { seven_cosets(output,r,0,4095,0,35,35); });
    const uint64_t total = count.lengths[2]/sizeof(U);
    const auto scale = 4095*per_point_scale, roots = 4095*per_point_test;
    const auto moments = class_step*per_class_moments, phase = class_step*per_class_phase;
    cout << "{\"roundtrip_fraction\":" << total-scale-roots-moments-phase
         << ",\"roundtrip_amplitude_scaling\":" << scale << ",\"root_flags\":" << roots
         << ",\"moments\":" << moments << ",\"class_phase\":" << phase
         << ",\"total_static_paid\":" << total << "}\n";
}
}  // namespace

int main(int argc, char** argv) try {
    if (argc != 2) throw runtime_error("usage: class_moments PLANE | --profile");
    share_rotations_and_norm = true;
    if (string(argv[1]) == "--profile") {
        profile_static_paid();
        return 0;
    }
    const int number = stoi(argv[1]);
    if (number < 0 || number > 9) throw runtime_error("invalid KMB plane");
#ifdef _WIN32
    if (number) _setmode(_fileno(stdout), _O_BINARY);
#endif
    ios::sync_with_stdio(false);
    Plane plane(number);
    walk(plane, [](Plane& output, const Row& row) { seven_cosets(output,row,0,4095,0,35,35); });
    for (U bit = mask_bits; bit < class_bits; ++bit) plane.gate({64,0,0,bit});
    plane.flush();
    if (!number) {
        cout << class_bits;
        for (int i = 1; i <= 9; ++i) cout << ' ' << plane.lengths[i];
        cout << '\n';
    }
} catch (const exception& error) {
    cerr << error.what() << '\n';
    return 1;
}
