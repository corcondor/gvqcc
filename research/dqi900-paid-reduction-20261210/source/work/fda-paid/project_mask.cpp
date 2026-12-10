#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <stdexcept>
#include <vector>

namespace {
using I = uint32_t;
using U = uint64_t;
constexpr I not_bit = 0x7fffffff;

struct Gate { uint8_t raw; I target = 0, condition = 0; };

struct Plan {
    std::vector<uint8_t> code;
    std::vector<I> targets, conditions, snapshot;
    std::vector<std::array<U, 6>> sorts;
    U saved_sort_ops = 0, cells = 0, replaced_hmr = 0;

    void emit(Gate gate) {
        code.push_back(gate.raw);
        if (gate.raw & 64) targets.push_back(gate.target);
        if (gate.raw & 128) conditions.push_back(gate.condition);
    }
    void cx(I source, I target) { emit({194, target, source}); }
    void push(I bit) { emit({129, 0, bit}); }
    void pop() { emit({1}); }

    void count_cell(I count_base, bool nested_carry) {
        if (nested_carry) {
            // Each saved condition reads a lower digit before that digit changes.
            for (I b = 0; b < 11; ++b) push(count_base + b);
            for (I i = 11; i; --i) {
                emit({66, count_base + i});
                pop();
            }
        } else {
            for (I i = 11; i; --i) {
                for (I b = 0; b < i; ++b) push(count_base + b);
                emit({66, count_base + i});
                for (I b = 0; b < i; ++b) pop();
            }
        }
        emit({66, count_base});
        ++cells;
    }
};

struct Cursor {
    const uint8_t* ops;
    const I* m;
    const I* c;
    U pc = 0;

    Gate read() {
        Gate gate{ops[pc++]};
        if (gate.raw & 64) gate.target = *m++;
        if (gate.raw & 128) gate.condition = *c++;
        return gate;
    }
};

struct Comparator { I a, b, flag; Cursor end; };

bool read_comparator(Cursor at, U stop, Comparator& output) {
    if (at.pc + 74 > stop || at.ops[at.pc] != 64) return false;
    const I flag = at.read().target;
    auto matches = [&](uint8_t op, I target, I condition) {
        const auto got = at.read();
        return got.raw == op && got.target == target && got.condition == condition;
    };
    const auto first = at.read();
    if (first.raw != 194) return false;
    const bool short_first = first.target == flag;
    if (!short_first && at.pc + 73 > stop) return false;
    const I a = first.condition;
    I b = first.target;
    if (short_first) {
        const auto clear = at.read();
        if (clear.raw != 192 || clear.target != flag) return false;
        b = clear.condition;
        if (!matches(194, b, a)) return false;
    } else if (!matches(194, flag, a) || !matches(192, flag, b) || !matches(194, flag, a)) return false;
    if ((a | b | flag) >> 31 || (a <= b ? b-a : a-b) < 12 ||
        (a <= flag && flag-a < 12) || (b <= flag && flag-b < 12)) return false;
    for (I j = 1; j < 12; ++j)
        if (!matches(194, b+j, a+j) || !matches(194, flag, a+j) ||
            !matches(192, flag, b+j) || !matches(194, flag, a+j)) return false;
    if (!matches(129, 0, flag)) return false;
    for (I j = 0; j < 12; ++j) if (!matches(194, a+j, b+j)) return false;
    if (!matches(1, 0, 0)) return false;
    for (I j = 0; j < 12; ++j) if (!matches(194, b+j, a+j)) return false;
    output = {a, b, flag, at};
    return true;
}

bool gray_sort(Cursor& cursor, U stop, I bits, Plan& plan) {
    Comparator first{}, next{};
    if (!read_comparator(cursor, stop, first)) return false;
    std::vector<Comparator> comparators{first};
    auto at = first.end;
    while (read_comparator(at, stop, next) && next.flag == first.flag) {
        comparators.push_back(next);
        at = next.end;
    }
    if (comparators.size() < 4096) return false;

    std::vector<I> words;
    words.reserve(2 * comparators.size());
    for (const auto& step : comparators) { words.push_back(step.a); words.push_back(step.b); }
    std::sort(words.begin(), words.end());
    words.erase(std::unique(words.begin(), words.end()), words.end());
    for (size_t j = 0; j < words.size(); ++j)
        if (words[j] > bits-12 || (j && words[j]-words[j-1] < 12)) throw std::runtime_error("sort words overlap");

    const U before = plan.code.size(), targets_before = plan.targets.size(), conditions_before = plan.conditions.size();
    for (I word : words) for (I j = 0; j < 11; ++j) plan.cx(word+j+1, word+j);
    for (size_t k = 0; k+1 < comparators.size(); ++k) {
        const auto [a,b,f,end] = comparators[k];
        plan.emit({64, f});
        for (I j = 0; j < 12; ++j) {
            plan.cx(a+j, b+j);
            plan.emit({192, f, b+j});
            plan.cx(a+j, f);
        }
        plan.push(f);
        for (I j = 0; j < 12; ++j) plan.cx(b+j, a+j);
        plan.pop();
        for (I j = 0; j < 12; ++j) plan.cx(a+j, b+j);
    }
    for (I word : words) for (I j = 11; j; --j) plan.cx(word+j, word+j-1);
    Cursor tail = comparators[comparators.size()-2].end;
    while (tail.pc != at.pc) plan.emit(tail.read()); // Keep the original final comparator's flag.
    const U spent = plan.code.size()-before;
    if (spent > at.pc-cursor.pc) throw std::runtime_error("unexpected Gray sort expansion");
    plan.saved_sort_ops += at.pc-cursor.pc-spent;
    plan.sorts.push_back({before, targets_before, conditions_before,
                          plan.code.size(), plan.targets.size(), plan.conditions.size()});
    cursor = at;
    return true;
}

std::vector<U> find_cells(const uint8_t* ops, U n) {
    struct Scope { U start = 0; I x = 0, z = 0, h = 0, sw = 0, nested = 0, conditional = 0; };
    std::vector<Scope> stack(1);
    std::vector<U> cells;
    for (U pc = 0; pc < n; ++pc) {
        const auto raw = ops[pc];
        if (raw == 129) { ++stack.back().nested; stack.push_back({pc}); }
        else if (raw == 1) {
            if (stack.size() == 1) throw std::runtime_error("unbalanced baseline condition");
            const auto scope = stack.back();
            stack.pop_back();
            if (scope.x == 10 && scope.z == 1 && scope.h == 10 && !scope.sw && !scope.nested && !scope.conditional)
                cells.push_back(scope.start);
        } else {
            auto& scope = stack.back();
            const auto op = raw & 127;
            scope.x += op == 49; scope.z += op == 48; scope.h += op == 80; scope.sw += op == 50;
            scope.conditional += (raw & 128) && (op >= 48 && op <= 50);
        }
    }
    if (stack.size() != 1 || cells.size() != 4026 || !std::is_sorted(cells.begin(), cells.end()))
        throw std::runtime_error("baseline does not have the pinned 4026 phase cells");
    return cells;
}

std::unique_ptr<Plan> build(const uint8_t* ops, const I* m, const I* c, U n, I bits, U begin, U end,
                            const uint8_t* public_bits, bool nested_carry) {
    auto plan = std::make_unique<Plan>();
    const auto cells = find_cells(ops, n);
    if (cells.front() <= end) throw std::runtime_error("phase cell overlaps the classical seam");
    std::vector<uint8_t> writes(bits), reads(public_bits, public_bits+bits);
    Cursor cursor{ops,m,c};
    std::vector<U> scopes, incoming;
    for (U pc = 0; pc < n; ++pc) {
        if (pc == begin) incoming = scopes;
        if (pc == end && scopes != incoming) throw std::runtime_error("cached seam crosses an outer condition");
        const auto gate = cursor.read();
        if (gate.raw == 129) scopes.push_back(pc);
        if (gate.raw == 1) {
            if (scopes.empty()) throw std::runtime_error("unbalanced condition");
            scopes.pop_back();
        }
        if (pc >= begin && pc < end) {
            const auto op = gate.raw & 127;
            if (op != 1 && (op < 64 || op > 66)) throw std::runtime_error("nonclassical operation inside cached seam");
            if (gate.raw & 64) writes.at(gate.target) = true;
        } else if (pc >= end) {
            if (gate.raw & 128) reads.at(gate.condition & not_bit) = true;
            if ((gate.raw & 127) == 66) reads.at(gate.target) = true;
        } else if ((gate.raw & 127) == 80) throw std::runtime_error("measurement before the projected cache");
    }
    for (I bit = 0; bit < bits; ++bit) if (writes[bit] && reads[bit]) plan->snapshot.push_back(bit);

    plan->code.reserve(109000000);
    plan->targets.reserve(109000000);
    plan->conditions.reserve(109000000);
    cursor = {ops,m,c};
    size_t cell = 0;
    unsigned depth = 0;
    while (cursor.pc <= cells.back()) {
        const U pc = cursor.pc;
        if (pc == end) for (I j = 0; j < plan->snapshot.size(); ++j) plan->cx(plan->snapshot[j], bits+12+j);
        if (pc >= begin && pc < end && pc+74 < end && gray_sort(cursor, end, bits, *plan)) continue;
        auto gate = cursor.read();
        const auto op = gate.raw & 127;
        if (op == 80) {
            gate.raw = (gate.raw & 128) | 64;  // Estimate with a fixed coin. This stage never feeds the decoder.
            plan->emit(gate);
            ++plan->replaced_hmr;
        } else if (op == 1 || (op >= 64 && op <= 66)) {
            plan->emit(gate);
            if (gate.raw == 129) ++depth;
            if (gate.raw == 1) --depth;
        }
        if (pc == cells[cell]) { plan->count_cell(bits, nested_carry); ++cell; }
    }
    while (depth) { plan->pop(); --depth; }
    if (cell != cells.size() || !plan->saved_sort_ops || plan->snapshot.empty()) throw std::runtime_error("incomplete projection");
    return plan;
}
}

extern "C" __declspec(dllexport) void* make_plan(const uint8_t* ops, const I* m, const I* c, U n,
                                                  I bits, U begin, U end, const uint8_t* public_bits) try {
    return build(ops,m,c,n,bits,begin,end,public_bits,false).release();
} catch (const std::exception& error) {
    std::fprintf(stderr, "%s\n", error.what());
    return nullptr;
}

extern "C" __declspec(dllexport) void* make_nested_plan(const uint8_t* ops, const I* m, const I* c, U n,
                                                         I bits, U begin, U end, const uint8_t* public_bits) try {
    return build(ops,m,c,n,bits,begin,end,public_bits,true).release();
} catch (const std::exception& error) {
    std::fprintf(stderr, "%s\n", error.what());
    return nullptr;
}

extern "C" __declspec(dllexport) void plan_info(const Plan* plan, U* shape, const void** data) {
    shape[0]=plan->code.size(); shape[1]=plan->targets.size(); shape[2]=plan->conditions.size();
    shape[3]=plan->snapshot.size(); shape[4]=plan->saved_sort_ops; shape[5]=plan->cells; shape[6]=plan->replaced_hmr;
    data[0]=plan->code.data(); data[1]=plan->targets.data(); data[2]=plan->conditions.data(); data[3]=plan->snapshot.data();
}

extern "C" __declspec(dllexport) U plan_sort_ranges(const Plan* plan, const void** data) {
    *data = plan->sorts.data();
    return plan->sorts.size();
}

extern "C" __declspec(dllexport) void free_plan(Plan* plan) { delete plan; }
