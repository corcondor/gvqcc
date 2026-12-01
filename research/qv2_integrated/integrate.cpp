// SPDX-License-Identifier: Apache-2.0
// Apply the published QV2 rewrite sites to the original full KMB.
#define main rank_search_main
#include "../q36c_exterior_quotient/rank.cpp"
#undef main
#include <sstream>

struct Retirement {
    u64 index;
    u32 target, bit, phase;
    bool flip;
    vector<u32> sources;
};

vector<Retirement> readRetirements(const char* path) {
    ifstream csv(path);
    string line;
    assert(getline(csv, line));
    vector<Retirement> sites;
    while (getline(csv, line)) {
        replace(line.begin(), line.end(), ',', ' ');
        istringstream row(line);
        Retirement s{};
        assert(row >> s.index >> s.target >> s.bit >> s.phase >> s.flip);
        for (u32 source; row >> source;) s.sources.push_back(source);
        assert(!s.sources.empty() && s.sources.size() <= 2);
        sites.push_back(move(s));
    }
    assert(sites.size() == 29);
    return sites;
}

int main(int argc, char** argv) {
    assert(argc == 5);
    Kmb tape;
    tape.load(argv[1]);
    assert(tape.nq == 889 && tape.nops == 58413215 && tape.nb == 155314);
    const string mode = argv[4];
    const bool retireCached = mode == "retired" || mode == "coupled";
    assert(mode == "hmr" || mode == "integrated" || retireCached);
    const auto sites = readRetirements(argv[3]);
    Opt writer(tape, false, 32);
    map<u64, KOp> selected;
    KDec decoder(tape);
    KOp op;
    while (decoder.next(op)) {
        const auto i = decoder.i - 1;
        if ((11202972 <= i && i <= 11318586) || (45071619 <= i && i <= 45516650)) selected.emplace(i, op);
    }

    // Reuse the published #536 guarded CCZ parity rewrite. The fresh bit starts zero.
    const u32 scratch = tape.nb;
    writer.scratch = 1;
    const auto a = selected.at(45516644);
    const auto b = selected.at(45516647);
    assert(a.base == OP_CCZ && b.base == OP_CCZ && !a.hascond && !b.hascond);
    assert(equal(a.q, a.q + 3, b.q));
    assert(selected.at(45516643).cond == 51439 && selected.at(45516646).cond == 51668);
    writer.patches[45516644] = {bitgate(plain(OP_BINV), OP_BINV, scratch)};
    writer.patches[45516647] = {bitgate(plain(OP_BINV), OP_BINV, scratch)};
    writer.patches[45516649] = {withcond(b, scratch), bitgate(plain(OP_BS0), OP_BS0, scratch), selected.at(45516649)};

    for (const auto& s : sites) {
        const auto h = selected.at(s.index);
        const auto repay = selected.at(s.index + 1);
        assert(h.base == OP_HMR && !h.hascond && h.q[0] == s.target && h.bit == s.bit);
        assert(repay.base == s.phase && repay.hascond && repay.cond == s.bit);
        auto& replacement = writer.patches[s.index];
        for (auto source : s.sources) replacement.push_back(plain(OP_CX, source, s.target));
        if (s.flip) replacement.push_back(plain(OP_X, s.target));
        writer.patches[s.index + 1] = {};
    }

    if (mode != "hmr") {
        // #550's one non-overlapping product pair. A duplicate of the old
        // terminal target clears the borrowed host without any new HMR.
        const u64 firstDuplicate = 11202972, lastDuplicate = 11318586;
        const u32 hostDuplicate = 888, oldTarget = 877, target = 882;
        for (auto i : {firstDuplicate, lastDuplicate}) {
            const auto gate = selected.at(i);
            assert(gate.base == OP_CCX && !gate.hascond);
            assert(gate.q[0] == 52 && gate.q[1] == 28 && gate.q[2] == target);
        }
        for (auto i = firstDuplicate; i <= lastDuplicate; ++i) {
            const auto gate = selected.at(i);
            assert(find(gate.q, gate.q + gate.nq, hostDuplicate) == gate.q + gate.nq);
        }
        writer.patches[firstDuplicate] = {plain(OP_CCX, 52, 28, hostDuplicate),
                                          plain(OP_CX, hostDuplicate, target)};
        writer.patches[lastDuplicate] = {plain(OP_CX, hostDuplicate, target),
                                         plain(OP_CX, target, hostDuplicate),
                                         plain(OP_CX, oldTarget, hostDuplicate)};

        // #546 pairs use clean, untouched hosts. Both targets follow a reset.
        const array<u32, 9> hosts{868, 881, 877, 879, 884, 885, 870, 878, 886};
        for (size_t j = 0; j < hosts.size(); ++j) {
            const auto first = 45407230 + 2 * j;
            const auto last = 45407308 + 2 * j;
            const auto left = selected.at(first);
            const auto right = selected.at(last);
            const auto host = hosts[j];
            assert(left.base == OP_CCX && right.base == OP_CCX && !left.hascond && !right.hascond);
            assert(left.q[1] == right.q[1]);
            for (auto i : {first, last}) {
                const auto reset = selected.at(i - 1);
                assert(reset.base == OP_R && !reset.hascond && reset.q[0] == selected.at(i).q[2]);
                assert(!writer.patches.count(i));
            }
            for (auto i = first; i <= last; ++i) {
                const auto original = selected.at(i);
                assert(find(original.q, original.q + original.nq, host) == original.q + original.nq);
                if (const auto patch = writer.patches.find(i); patch != writer.patches.end()) {
                    for (const auto& gate : patch->second) {
                        assert(find(gate.q, gate.q + gate.nq, host) == gate.q + gate.nq);
                    }
                }
            }
            writer.patches[first] = {plain(OP_CCX, left.q[0], left.q[1], host), plain(OP_CX, host, left.q[2])};
            writer.patches[last] = {plain(OP_CX, host, right.q[2]), plain(OP_CX, right.q[2], host)};
            if (retireCached) {
                const auto cut = 45407263 - 2 * j;
                const auto h = selected.at(cut);
                const auto z = selected.at(cut + 1);
                assert(h.base == OP_HMR && !h.hascond && h.q[0] == left.q[2] && h.bit == 50280);
                assert(z.base == OP_CZ && z.hascond && z.cond == h.bit);
                assert(z.q[0] == left.q[0] && z.q[1] == left.q[1]);
                assert(!writer.patches.count(cut) && !writer.patches.count(cut + 1));
                writer.patches[cut] = {plain(OP_CX, host, h.q[0])};
                writer.patches[cut + 1] = {};
                if (mode == "coupled") {
                    // Draw the original simulator coin on a proven-zero wire.
                    writer.patches[cut].push_back(h);
                }
            }
        }
    }
    // A removed measurement may only change an internal bit that is dead before
    // its next unconditional write. Check this on the complete rewritten tape.
    if (retireCached) {
        map<u32, vector<u32>> deadCoins;
        vector<u32> scopes;
        KDec replay(tape);
        while (replay.next(op)) {
            const auto i = replay.i - 1;
            const auto patch = writer.patches.find(i);
            if (patch != writer.patches.end() && op.base == OP_HMR) deadCoins.emplace(op.bit, scopes);
            auto check = [&](const KOp& gate) {
                assert(!gate.hascond || !deadCoins.count(gate.cond & 0x7fffffffu));
                if (gate.base == OP_POP) {
                    if (gate.hascond) scopes.push_back(gate.cond);
                    else {
                        assert(!scopes.empty());
                        scopes.pop_back();
                    }
                }
                if (!gate.hasbit) return;
                const auto dead = deadCoins.find(gate.bit);
                if (dead == deadCoins.end()) return;
                assert(gate.base != OP_BINV);
                if (!gate.hascond && (gate.base == OP_HMR || gate.base == OP_BS0 || gate.base == OP_BS1)
                    && scopes.size() <= dead->second.size()
                    && equal(scopes.begin(), scopes.end(), dead->second.begin())) {
                    deadCoins.erase(dead);
                }
            };
            if (patch == writer.patches.end()) check(op);
            else for (const auto& replacement : patch->second) check(replacement);
        }
    }
    writer.write(argv[2]);
}
