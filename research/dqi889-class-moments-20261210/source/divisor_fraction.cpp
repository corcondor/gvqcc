// SPDX-License-Identifier: Apache-2.0
// 70 moments -> generalized continued fraction -> residues on cyclic cosets.
#define DQI_RANK34_LIBRARY
#include "rank34_tail.cpp"
#undef DQI_RANK34_LIBRARY

namespace {
constexpr int rank_bound = 35;
constexpr int selected = 882, within = 883, was_active = 884, is_root = 888;
const Vec bank_a = range(840, 12), bank_b = range(852, 12), bank_c = range(864, 12);
const Vec rank_index = range(876, 6);
using Words = vector<Vec>;
bool share_rotations_and_norm = false;

struct Row {
    Words even, odd, moment_order;
    Vec previous, borrow;

    explicit Row(int first) {
        for (int i = first; i < rank_bound; ++i) {
            even.push_back(word(2*i));
            odd.push_back(word(2*i+1));
            borrow.insert(borrow.end(), odd.back().begin(), odd.back().end());
        }
        moment_order = even;
        moment_order.insert(moment_order.end(), odd.begin(), odd.end());
        if (first) previous = word(2*(first-1));
    }
    int size() const { return int(even.size()); }
};

void add_exact_zero(const Vec& controls, const Vec& targets, const Vec& borrow) {
    for (int q : controls) x(q);
    for (size_t i = 1; i < targets.size(); ++i) cx(targets[0], targets[i]);
    mcx(controls, targets[0], borrow, false);
    for (size_t i = targets.size(); i-- > 1;) cx(targets[0], targets[i]);
    for (int q : controls) x(q);
}

// For an active block the first nonzero even word is its leading term.
// A consumed block has zero even words except for its last one, so an
// immediately preceding zero marks an interior block slot or a zero suffix.
void toggle_index(const Row& row) {
    const size_t begin = tape.size();
    const int prior = 875;
    x(prior);
    if (!row.previous.empty()) eqword(row.previous, 0, prior, row.borrow);
    const Vec nz = range(840, row.size());
    for (int i = 0; i < row.size(); ++i) {
        x(nz[i]);
        eqword(row.even[i], 0, nz[i], row.borrow);
    }
    constexpr int group_size = 6;
    const Vec group = range(882, (row.size()+group_size-1)/group_size);
    if (share_rotations_and_norm) {
        for (int g = 0; g < int(group.size()); ++g) {
            x(group[g]);
            eqword(subvec(nz,g*group_size,min(group_size,row.size()-g*group_size)),
                   0,group[g],row.borrow);
        }
    }
    const size_t flags = tape.size();
    Vec prefix{prior};
    for (int i = 0; i < row.size(); ++i) {
        if (share_rotations_and_norm && i % group_size == 0) {
            prefix.resize(1);
            prefix.insert(prefix.end(),group.begin(),group.begin()+i/group_size);
        }
        prefix.push_back(nz[i]);
        // The remembered preceding block and current word are positive
        // controls. All earlier words must be zero.
        x(prior);
        x(nz[i]);
        add_exact_zero(prefix, select_bits(i+1, rank_index), row.borrow);
        x(nz[i]);
        x(prior);
    }
    undo(begin, flags);
}

void toggle_leq(int limit, int target, const Vec& borrow) {
    // [index <= limit] is the disjoint union of equality and the choices
    // whose most significant differing bit is zero in index and one in limit.
    eqword(rank_index, limit, target, borrow);
    for (int bit = 0; bit < int(rank_index.size()); ++bit)
        if ((limit >> bit) & 1)
            eqword(subvec(rank_index, bit, int(rank_index.size())-bit),
                   (limit >> bit)-1, target, borrow);
}

void toggle_interval(int low, int high, int target, const Vec& borrow) {
    toggle_leq(high, target, borrow);
    if (low) toggle_leq(low-1, target, borrow);
}

void swap_word(int control, const Vec& left, const Vec& right) {
    for (int k = 0; k < 12; ++k) cswap(control, left[k], right[k]);
}

void permute(const Words& wires, const Vec& desired, int control = selected) {
    assert(wires.size() == desired.size());
    Vec current = range(0, int(desired.size()));
    for (int i = 0; i < int(desired.size()); ++i) {
        auto p = find(current.begin()+i, current.end(), desired[i]);
        assert(p != current.end());
        const int j = int(p-current.begin());
        if (j == i) continue;
        swap_word(control, wires[i], wires[j]);
        swap(current[i], current[j]);
    }
}

void rotate_words(const Words& wires, int amount, int control) {
    const int n = int(wires.size());
    const int shift = ((amount % n) + n) % n;
    if (!shift) return;
    Vec order = range(0,n);
    rotate(order.begin(),order.begin()+shift,order.end());
    permute(wires,order,control);
}

void rotate_by_index(const Words& wires, bool to_right) {
    for (int bit = 0; bit < int(rank_index.size()); ++bit)
        rotate_words(wires,(to_right ? -1 : 1)*(1<<bit),rank_index[bit]);
}

void active(const Row& row) {
    x(was_active);
    eqword(rank_index, 0, was_active, row.borrow);
}

// In the active case the factor is nonzero. In the inactive case the two
// evaluations use identical factors and erase their temporary regardless.
void scale(const Vec& factor, const Words& targets, const Vec& work, bool divide) {
    if (targets.empty()) return;
    const size_t start = tape.size();
    inverse12(factor, bank_a, work);
    const size_t ready = tape.size();
    for (size_t i = 0; i < targets.size(); ++i) {
        const auto& target = targets[i];
        const bool reciprocal = divide ^ (share_rotations_and_norm && (i % 2 != 0));
        const Vec& effective = reciprocal ? bank_a : factor;
        add_product(effective, target, bank_b);
        swap_word(was_active, target, bank_b);
        swap_word(was_active, factor, bank_a);
        add_product(effective, target, bank_b);
        if (!share_rotations_and_norm) swap_word(was_active, factor, bank_a);
    }
    if (share_rotations_and_norm && (targets.size() % 2 != 0)) swap_word(was_active,factor,bank_a);
    undo(start, ready);
}

void copy_selected(const Vec& from, const Vec& to, int control) {
    for (int k = 0; k < 12; ++k) cc(control, from[k], to[k]);
}

void invert_series(const Row& row) {
    const auto& w = row.moment_order;
    const int r = row.size();
    // H^256 = 1 modulo z^L for L <= 70 and H(0)=1. Each pass
    // multiplies the current H by H^stride, high coefficient first.
    for (int stride : {2, 4, 16}) {
        const Vec power = basis_image(stride);
        for (int j = 2*r-1; j >= stride; --j) {
            const int last = min(r, 2*r-j);
            const int check = last == r ? was_active : within;
            if (check == within) toggle_interval(1, last, within, row.borrow);
            for (int k = 1; k <= j/stride; ++k) {
                copy_selected(w[k], bank_a, check);
                const int other = j-stride*k;
                if (other == 0) add_linear(bank_a, w[j], power);
                else bilinear(bank_a, power, w[other], identity, w[j]);
                copy_selected(w[k], bank_a, check);
            }
            if (check == within) toggle_interval(1, last, within, row.borrow);
        }
    }
}

void contract(const Row& row) {
    const auto& w = row.moment_order;
    const int r = row.size();
    toggle_index(row);
    if (share_rotations_and_norm) {
        active(row);
        rotate_by_index(w,false);
        rotate_words(w,-1,was_active);
    } else {
        for (int k = 2; k <= r; ++k) {
            eqword(rank_index, k, selected, row.borrow);
            rotate_words(w,k-1,selected);
            eqword(rank_index, k, selected, row.borrow);
        }
        active(row);
    }
    scale(w.front(), Words(w.begin()+1, w.end()), subvec(bank_c,0,9), true);
    invert_series(row);
    if (share_rotations_and_norm) {
        // Move the leading term to the last slot, then rotate the odd
        // half so that its padding and leading term align with H.
        rotate_words(w,1,was_active);
        rotate_by_index(row.odd,true);
        for (int j = 0; j < r; ++j) {
            toggle_interval(j+1,r,within,row.borrow);
            swap_word(within,row.even[j],row.odd[j]);
            toggle_interval(j+1,r,within,row.borrow);
        }
        active(row);
    } else {
        active(row);
        for (int k = 1; k <= r; ++k) {
            eqword(rank_index, k, selected, row.borrow);
            Vec order(2*r);
            for (int j = 0; j < r; ++j) {
                order[j] = j < k-1 ? 2*r-k+1+j : j == k-1 ? 0 : j+1;
                order[r+j] = j < k ? 1+j : r+j-k+1;
            }
            permute(w, order);
            eqword(rank_index, k, selected, row.borrow);
        }
    }
    toggle_index(row);
}

void assemble(const Row& row) {
    const int r = row.size();
    toggle_index(row);
    for (int k = 1; k <= r; ++k) {
        eqword(rank_index, k, selected, row.borrow);
        swap_word(selected, row.even[k-1], bank_c);
        if (!share_rotations_and_norm) {
            for (int j = 0; j < k; ++j) swap_word(selected, row.even[j], row.odd[j]);
            rotate_words(row.odd,k,selected);
        }
        eqword(rank_index, k, selected, row.borrow);
    }
    if (share_rotations_and_norm) {
        for (int j = 0; j < r; ++j) {
            toggle_interval(j+1,r,within,row.borrow);
            swap_word(within,row.even[j],row.odd[j]);
            toggle_interval(j+1,r,within,row.borrow);
        }
        rotate_by_index(row.odd,false);
    }
    // Even now holds H and the shifted numerator. Odd holds D'-1 with
    // zero padding. Updating from high sources toward low preserves H until
    // all its contributions to higher coefficients have been accumulated.
    for (int h = r-1; h >= 1; --h) {
        toggle_interval(h, r, within, row.borrow);
        copy_selected(row.even[h-1], bank_a, within);
        for (int j = h+1; j <= r; ++j)
            add_product(bank_a, row.odd[j-h-1], row.even[j-1]);
        copy_selected(row.even[h-1], bank_a, within);
        toggle_interval(h, r, within, row.borrow);
    }
    active(row);
    for (int j = 0; j < r; ++j) copy_selected(row.odd[j], row.even[j], was_active);
    // The last odd word is padding on every active branch. It remains
    // unchanged on inactive branches, where scale acts as identity.
    scale(bank_c, Words(row.odd.begin(), row.odd.end()-1), subvec(row.odd.back(),0,9), false);
    if (share_rotations_and_norm) rotate_by_index(row.odd,true);
    for (int k = 1; k <= r; ++k) {
        eqword(rank_index, k, selected, row.borrow);
        if (!share_rotations_and_norm) rotate_words(row.odd,-k,selected);
        swap_word(selected, row.odd[k-1], bank_c);
        eqword(rank_index, k, selected, row.borrow);
    }
    for (int j = 0; j < r; ++j) swap_word(was_active, row.even[j], row.odd[j]);
    active(row);
    toggle_index(row);
}

void rational_function() {
    const Row all(0);
    // Reorder S1..S70 so that the first 35 occupy the even words.
    Vec order(70);
    for (int i = 0; i < 35; ++i) order[2*i] = i, order[2*i+1] = 35+i;
    x(selected);
    Words wires;
    for (int j = 0; j < 70; ++j) wires.push_back(word(j));
    // The root shuffle is always executed and uses free SWAPs.
    const size_t start = tape.size();
    permute(wires, order);
    for (size_t k = start; k < tape.size(); ++k) {
        auto& g = tape[k];
        g = {34, g.b, g.t};
    }
    x(selected);
    for (int i = 0; i < 35; ++i) contract(Row(i));
    for (int i = 34; i >= 0; --i) assemble(Row(i));
}

template<size_t N, class MaskColumn>
void add_mask_phase(int position, const Vec& left, const Vec& right,
                    const int (&terms)[N][3], MaskColumn mask_column) {
    constexpr U parity = mask_bits;
    for (const auto& term : terms) {
        const auto u = select_bits(term[0],left), v = select_bits(term[1],right);
        clear_bit(parity);
        const int mask = mask_column(term[2]);
        for (int k = 0; k < 12; ++k)
            if ((mask >> k) & 1) xor_bit(parity, 12*position+k);
        const auto start = tape.size();
        for (size_t k = 1; k < u.size(); ++k) cx(u[k],u[0]);
        for (size_t k = 1; k < v.size(); ++k) cx(v[k],v[0]);
        const auto ready = tape.size();
        tape.push_back({176, U(is_root), U(u[0]), U(v[0]), parity});
        undo(start,ready);
    }
}

void apply_norm_phase(int position) {
    static const Tower field = tower(12);
    const Vec normal = range(876,6), work = range(882,3);
    const Vec lower = subvec(bank_c,0,6), upper = subvec(bank_c,6,6);
    const size_t start = tape.size();
    linear_transform(bank_c,field.to);
    anf(lower,normal,{},1,[](int x) {return multiplyF(x,x,6);});
    anf(upper,normal,{},1,[&](int x) {return multiplyF(field.delta,multiplyF(x,x,6),6);});
    smul(lower,upper,normal,t6);
    inplace_inverse64(normal,work);
    for (int i = 0; i < 6; ++i) cx(upper[i],lower[i]); // quadratic conjugation
    linear_transform(bank_c,field.from);
    // At a root bank_a is zero and can be the destination of N times the
    // conjugate. Only those lanes receive the phase.
    add_product(bank_c,bank_b,bank_a);
    linear_transform(bank_a,field.to);
    const size_t ready = tape.size();
    for (int half = 0; half < 2; ++half)
        add_mask_phase(position,subvec(bank_a,6*half,6),normal,t6,
                       [&](int c) {return field.from[c << (6*half)];});
    undo(start,ready);
}

void residue(const Row& row, int exponent) {
    const int root = pw(2, exponent);
    const size_t start = tape.size();
    x(bank_a[0]);
    add_scaled(row.odd[0], bank_a, root);
    add_scaled(row.odd[1], bank_a, mul(root, root));
    eqword(bank_a, 0, is_root, subvec(bank_c,0,10), true);
    add_scaled(row.even[0], bank_b, 1);
    add_scaled(row.odd[0], bank_c, 1);
    const int position = (4095-exponent)%4095;
    if (share_rotations_and_norm) {
        const size_t ready = tape.size();
        apply_norm_phase(position);
        undo(start,ready);
    } else {
        inverse12(bank_c, bank_a, range(876,9));
        const size_t ready = tape.size();
        // At a root bank_a was zero before inversion. The derivative of the
        // squared coset modulus is zero, so bank_c is the true derivative there.
        add_mask_phase(position,bank_a,bank_b,product_terms,[](int c) {return c;});
        undo(start,ready);
    }
}

void cosets(const Row& row, int depth, int order, int offset, int nwords, int dwords) {
    if (order == 1) {
        residue(row, offset);
        return;
    }
    constexpr array<int,5> factors{13,7,5,3,3};
    const int child = order/factors[depth];
    assert(child*factors[depth] == order);
    for (int k = 0; k < factors[depth]; ++k) {
        const int next = offset + k*(4095/order);
        const int c = pw(2, (child*next)%4095), c2 = mul(c,c);
        const size_t start = tape.size();
        for (int j = child; j < nwords; ++j)
            add_scaled(row.even[j], row.even[j%child], pw(c,j/child));
        for (int j = 2*child; j < dwords; ++j)
            add_scaled(row.odd[j], row.odd[j%(2*child)], pw(c2,j/(2*child)));
        const size_t folded = tape.size();
        cosets(row,depth+1,child,next,min(nwords,child),min(dwords,2*child));
        undo(start,folded);
    }
}
} // namespace

int main(int argc, char** argv) try {
    if (argc != 2 && !(argc == 3 && string(argv[2]) == "--shared"))
        throw runtime_error("usage: divisor_fraction OUTPUT.kmb [--shared]");
    share_rotations_and_norm = argc == 3;
    const size_t start = tape.size();
    rational_function();
    const size_t decoded = tape.size();
    cosets(Row(0),0,4095,0,35,35);
    undo(start,decoded);
    clear_bit(mask_bits);
    write_kernel(argv[1],mask_bits+1);
} catch (const exception& error) {
    cerr << error.what() << '\n';
    return 1;
}
