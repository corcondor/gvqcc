// Reuse the pinned #682 KMB reader, bit-parallel simulator, and writer.
#include "dispatch_support.hpp"

constexpr int public_bits = 49140;
constexpr int leaf = 888;
constexpr int gap = 875;
constexpr int other = 873;

struct Block {
    int bits = 0;
    U paid = 0;
    vector<G> gates;

    explicit Block(const string& file) { gates = read_solve(file, bits, paid); }
};

void apply_block(W& w, const Block& block) {
    for (auto gate : block.gates) {
        if (gate.t & 64) gate.m += public_bits;
        if (gate.t & 128) gate.k += public_bits;
        w.add(gate);
    }
}

void check_selector_liveness(const Block& block) {
    for (const auto& gate : block.gates) {
        assert(gate.a != leaf && gate.a != gap && gate.b != leaf && gate.b != gap
               && gate.c != leaf && gate.c != gap);
    }
}

void scan(W& w, int enabled) {
    const int scratch = 840;
    for (int j = 0; j < M; ++j) {
        // Walk P(x), V(x) in the original 70 words. Root scoring is in place.
        for (int i = 1; i < N; ++i) {
            for (int b = 0; b < 12; ++b) {
                w.cx(i * 12 + b, b);
                w.cx(420 + i * 12 + b, 420 + b);
            }
        }
        int monic = ex[(35 * j) % M];
        w.constant(0, monic);
        for (int b = 0; b < 12; ++b) w.x(b);
        int prior = enabled;
        for (int b = 0; b < 12; ++b) {
            w.add({49, prior, b, scratch + b});
            prior = scratch + b;
        }
        for (int b = 0; b < 12; ++b) {
            // Move x^-1 from the quantum value into the public mask, as #682 does.
            int public_column = mul(inv(ex[j]), 1 << b);
            for (int k = 0; k < 12; ++k) {
                if (public_column & (1 << k))
                    w.add({160, prior, 420 + b, -1, 0, I(12 * j + k)});
            }
        }
        for (int b = 11; b >= 0; --b) {
            I coin = public_bits + b;
            w.add({80, scratch + b, -1, -1, coin});
            w.add({160, b == 0 ? enabled : scratch + b - 1, b, -1, 0, coin});
        }
        for (int b = 0; b < 12; ++b) w.x(b);
        w.constant(0, monic);
        for (int i = N - 1; i > 0; --i) {
            for (int b = 0; b < 12; ++b) {
                w.cx(420 + i * 12 + b, 420 + b);
                w.cx(i * 12 + b, b);
            }
        }
        for (int i = 1; i < N; ++i) {
            w.scale(12 * i, ex[i]);
            w.scale(420 + 12 * i, ex[i]);
        }
    }
}

void as_retained_moments(Fixture& fixture) {
    for (int lane = 0; lane < 64; ++lane) {
        int p[36] = {}, n[35] = {}, moments[35] = {};
        p[35] = 1;
        for (int i = 0; i < 35; ++i) {
            for (int k = 0; k < 12; ++k) {
                p[i] |= ((fixture.q[12 * i + k] >> lane) & 1) << k;
                n[i] |= ((fixture.q[420 + 12 * i + k] >> lane) & 1) << k;
            }
        }
        for (int k = 0; k < 35; ++k) {
            int pos = 34 - k;
            int coefficient = mul(n[34], p[pos]);
            if (pos > 0) coefficient ^= n[pos - 1];
            for (int j = 1; j <= k; ++j) coefficient ^= mul(p[35 - j], moments[k - j]);
            moments[k] = coefficient;
            for (int b = 0; b < 12; ++b) {
                U mask = U(1) << lane;
                U& q = fixture.q[420 + 12 * k + b];
                q = (q & ~mask) | (U((coefficient >> b) & 1) << lane);
            }
        }
    }
}

int main(int argc, char** argv) {
    assert(argc == 2 || (argc == 3 && string(argv[2]) == "shared"));
    const bool shared = argc == 3;
    int x = 1;
    for (int i = 0; i < M; ++i) {
        ex[i] = ex[i + M] = x;
        lg[x] = i;
        x <<= 1;
        if (x & F) x ^= 0x1053;
    }
    assert(x == 1);
    Q = 889;
    for (int i = 16; i >= 0; --i) prof.push_back(i);
    Block selector("profile_selector.kmb");
    Block shear("weighted_forward.kmb"), unshear("weighted_reverse.kmb");
    Block forward("deferred_forward.kmb");
    Block reverse(shared ? "shared_reverse.kmb" : "deferred_reverse.kmb");
    Block leaf_forward("leaf_forward.kmb"), leaf_reverse("leaf_reverse.kmb");
    Block gap_forward("gap_forward.kmb"), gap_reverse("gap_reverse.kmb");
    for (auto block : {&shear, &unshear, &forward, &leaf_forward,
                       &leaf_reverse, &gap_forward, &gap_reverse})
        check_selector_liveness(*block);
    if (!shared) check_selector_liveness(reverse);
    B = public_bits + max({12, selector.bits, forward.bits, reverse.bits,
                           leaf_forward.bits, leaf_reverse.bits, gap_forward.bits, gap_reverse.bits});
    assert(shear.bits == 0 && unshear.bits == 0);
    Fixture fixture;
    as_retained_moments(fixture);
    W w(fixture, true);
    apply_block(w, selector);
    assert(w.q == fixture.q && w.phase == 0);  // all fixture lanes have the full profile
    apply_block(w, shear);
    auto round_trip = [&](const Block& fwd, const Block& rev, int enable) {
        U start = w.paid;
        apply_block(w, fwd);
        auto phase_before = w.phase;
        scan(w, enable);
        auto phase_after = w.phase;
        apply_block(w, rev);
        assert(w.phase == phase_after);
        if (enable != other) assert(phase_before == phase_after);
        assert(w.paid - start == fwd.paid + rev.paid + 12 * M);
    };
    if (shared) {
        round_trip(leaf_forward, leaf_reverse, leaf);
        round_trip(gap_forward, gap_reverse, gap);
    }
    // Predicates are disjoint. In these scans q873 is free, even though it is
    // borrowed for zero tests during conversion. It must be clear during F/F^-1.
    apply_block(w, forward);
    w.x(other);
    w.cx(leaf, other);
    w.cx(gap, other);
    U before = w.paid;
    scan(w, other);
    assert(w.paid - before == 12 * M);
    w.cx(gap, other);
    w.cx(leaf, other);
    w.x(other);
    apply_block(w, reverse);
    if (!shared) {
        round_trip(leaf_forward, leaf_reverse, leaf);
        round_trip(gap_forward, gap_reverse, gap);
    }
    apply_block(w, unshear);
    if (!shared) apply_block(w, selector);
    assert(w.q == w.init && w.phase == fixture.expected);
    assert(equal(w.cl.begin(), w.cl.begin() + public_bits, w.ci.begin()));
    U expected_paid = (shared ? 1 : 2) * selector.paid + shear.paid + unshear.paid + forward.paid
        + reverse.paid + leaf_forward.paid + leaf_reverse.paid + gap_forward.paid
        + gap_reverse.paid + 3 * 12 * M;
    assert(w.paid == expected_paid);
    w.write(argv[1]);
    cout << "Q=" << Q << " paid=" << w.paid << " ops=" << w.n
         << " HMR=" << w.counts[80] << " bits=" << B << '\n';
}
