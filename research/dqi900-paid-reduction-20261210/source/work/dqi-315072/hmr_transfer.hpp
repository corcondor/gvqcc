// Derived from corcondor/gvqcc PR #663, research/dqi_hmr_transfer24/hmr_swap.cpp.
// Find and validate the same transport after the chart cache has moved the body.
#pragma once
#include <map>

using Edits = std::map<U, std::vector<Op>>;

inline Edits hmr_transfer(KMB &tape) {
    constexpr I flag = 261;
    constexpr std::array<I, 12> x{76,145,271,503,427,106,822,497,829,632,640,666};
    constexpr std::array<I, 12> y{54,151,121,83,243,48,328,232,287,188,97,215};
    constexpr std::array<I, 12> z{223,448,349,320,325,119,590,783,401,416,345,591};
    enum class Step { find_first, first, diagonal, second, gap_one, restore, middle, measure, swap, done };
    Step step = Step::find_first;
    Edits edits;
    unsigned index = 0, phases = 0, middle_ops = 0, removed = 0;
    I outcome = 0;
    auto require = [](bool condition) {
        if (!condition) throw std::runtime_error("HMR transfer does not match the pinned decoder body");
    };
    auto touches = [](Op op, auto test) {
        return (op.arity() >= 1 && test(op.a)) || (op.arity() >= 2 && test(op.b)) ||
               (op.arity() == 3 && test(op.t));
    };
    const auto is_x = [&](I q) { return std::find(x.begin(), x.end(), q) != x.end(); };
    const auto x_or_flag = [&](I q) { return q == flag || is_x(q); };
    for (U pc = 0; pc < tape.N; ++pc) {
        const auto op = tape.next(pc);
        if (step == Step::find_first && op == Op{0x31, flag, y[0], x[0]}) step = Step::first;
        if (step == Step::diagonal && op == Op{0x31, flag, x[0], z[0]}) step = Step::second;
        if (step == Step::middle && op.raw == 0x50 && op.a == y.back()) {
            require(middle_ops == 646);
            outcome = op.m;
            step = Step::measure;
        }
        switch (step) {
            case Step::first:
                require(op == Op{0x31, flag, y[index], x[index]});
                edits[pc] = {};
                ++removed;
                if (++index == x.size()) { step = Step::diagonal; index = 0; }
                break;
            case Step::diagonal:
                if (touches(op, is_x)) {
                    require(op.raw == 0xa0 && op.a == flag && is_x(op.b));
                    edits[pc] = {{0x90, op.b, 0, 0, 0, op.c}};
                    ++phases;
                }
                break;
            case Step::second:
                require(op == Op{0x31, flag, x[index], z[index]});
                edits[pc] = {{0x21, x[index], z[index]}};
                ++removed;
                if (++index == x.size()) { step = Step::gap_one; index = 0; }
                break;
            case Step::gap_one:
                require(!touches(op, is_x));
                step = Step::restore;
                break;
            case Step::restore: {
                const unsigned j = index / 2;
                const bool odd = index % 2;
                require(op == Op{0x21, odd ? y[j] : z[j], x[j]});
                if (odd) edits[pc] = {};
                if (++index == 2 * x.size()) { step = Step::middle; index = 0; }
                break;
            }
            case Step::middle:
                require(!touches(op, x_or_flag));
                ++middle_ops;
                break;
            case Step::measure: {
                const unsigned j = x.size() - 1 - index / 5;
                switch (index % 5) {
                    case 0:
                        require(op == Op{0x50, y[j], 0, 0, outcome});
                        edits[pc] = {{0x50, x[j], 0, 0, outcome}, {0xa0, flag, z[j], 0, 0, outcome}};
                        break;
                    case 1: require(op == Op{0x90, x[j], 0, 0, 0, outcome}); edits[pc] = {}; break;
                    case 2: case 4: require(op == Op{0x21, z[j], x[j]}); edits[pc] = {}; break;
                    case 3: require(op == Op{0xa0, flag, x[j], 0, 0, outcome}); edits[pc] = {}; break;
                }
                if (++index == 5 * x.size()) { step = Step::swap; index = 0; }
                break;
            }
            case Step::swap: {
                const unsigned j = index / 2;
                const bool odd = index % 2;
                require(op == Op{0x21, odd ? y[j] : x[j], odd ? x[j] : y[j]});
                edits[pc] = {};
                if (++index == 2 * x.size()) step = Step::done;
                break;
            }
            case Step::find_first: case Step::done: break;
        }
    }
    tape.check();
    require(step == Step::done && phases == 12 && removed == 24);
    std::fill(std::begin(tape.off), std::end(tape.off), U{0});
    return edits;
}
