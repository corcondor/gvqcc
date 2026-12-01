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
    assert(mode == "hmr" || mode == "integrated");
    const auto sites = readRetirements(argv[3]);
    Opt writer(tape, false, 32);
    map<u64, KOp> selected;
    KDec decoder(tape);
    KOp op;
    while (decoder.next(op)) {
        const auto i = decoder.i - 1;
        if ((45071619 <= i && i <= 45516650)) selected.emplace(i, op);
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

    if (mode == "integrated") {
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
        }
    }
    writer.write(argv[2]);
}
