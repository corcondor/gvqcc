#pragma once
#include <unordered_map>

// Keep charges whose conditions depend only on the public mask. HMR coins
// are classified conservatively, so an uncertain guard never enters this sum.
struct MaskPaidStep { Op gate; I charge = 0; U measurement = 0; };

inline std::vector<MaskPaidStep> mask_paid_projection(KMB &body, bool include_coins) {
    constexpr uint8_t mask = 1, coin = 2;
    std::unordered_map<U,I> charges;
    if (body.B < 1396713+8292) throw std::invalid_argument("missing original mask-cache indices");
    std::vector<uint8_t> bits(body.B);
    std::fill_n(bits.begin(),49140,mask);
    std::fill_n(bits.begin()+1396713,8292,mask);
    std::fill(std::begin(body.off),std::end(body.off),U{0});
    struct Scope { U start; uint8_t deps; I charge = 0, ccx = 0, ccz = 0, hmr = 0, nested = 0, other = 0; };
    std::vector<Scope> scopes{{0,0}};
    for (U pc = 0; pc < body.N; ++pc) {
        const auto op = body.next(pc);
        const auto kind = op.code();
        const uint8_t deps = scopes.back().deps | (op.cond() ? bits.at(op.c & 0x7fffffff) : 0);
        if (kind == 1) {
            if (op.cond()) {
                ++scopes.back().nested;
                scopes.push_back({pc,deps});
            }
            else {
                const auto& scope = scopes.back();
                const bool phase_cell = scope.ccx == 10 && scope.ccz == 1 && scope.hmr == 10 &&
                                        !scope.nested && !scope.other;
                if (scope.charge && !phase_cell) charges[scope.start] = scope.charge;
                scopes.pop_back();
            }
        } else if (op.paid() && (deps == mask || include_coins)) {
            auto& scope = scopes.back();
            if (op.cond()) { charges[pc] = 1; ++scope.other; }
            else if (scopes.size() > 1) {
                ++scope.charge;
                if (kind == 49) ++scope.ccx;
                else if (kind == 48) ++scope.ccz;
                else ++scope.other;
            }
        } else if ((kind >= 64 && kind <= 66) || kind == 80) {
            const auto old = bits.at(op.m);
            const bool guarded = op.cond() || scopes.size() > 1;
            bits[op.m] = deps | (kind == 80 ? coin : 0) | (guarded || kind == 66 ? old : 0);
            if (kind == 80) ++scopes.back().hmr;
        }
    }
    body.check();
    std::fill(std::begin(body.off),std::end(body.off),U{0});
    if (scopes.size() != 1) throw std::logic_error("unbalanced forward paid projection");

    struct Frame { size_t pop = 0; bool kept = false; std::vector<I> kills; };
    std::vector<Frame> stack(1);
    std::vector<MaskPaidStep> reverse;
    std::fill(bits.begin(),bits.end(),0);
    U targets = body.sizes[8]/4, conditions = body.sizes[9]/4;
    U total = 0;
    for (U pc = body.N; pc-- > 0;) {
        Op op{body.cols[1][pc]};
        if (op.raw & 64) op.m = body.v[8][--targets];
        if (op.cond()) op.c = body.v[9][--conditions];
        const I guard = op.c & 0x7fffffff;
        const auto kind = op.code();
        const auto mark = charges.find(pc);
        const I weight = mark == charges.end() ? 0 : mark->second;
        if (kind == 1) {
            if (!op.cond()) {
                stack.push_back({reverse.size()});
                reverse.push_back({{255},0});
            } else {
                auto frame = std::move(stack.back());
                stack.pop_back();
                if (frame.kept || weight) {
                    reverse[frame.pop].gate.raw = 1;
                    if (weight) reverse.push_back({{0},weight});
                    reverse.push_back({op,0});
                    stack.back().kept = true;
                    bits[guard] = 1;
                    total += weight;
                }
                for (I killed : frame.kills) bits[killed] = 1;
            }
        } else if (weight) {
            reverse.push_back({{op.raw,0,0,0,0,op.c},weight});
            bits[guard] = 1;
            stack.back().kept = true;
            total += weight;
        } else if (((kind >= 64 && kind <= 66) || kind == 80) && bits.at(op.m)) {
            const bool conditioned = op.cond();
            if (kind == 80) op.raw = (op.raw & 128) | 64;
            reverse.push_back({op,0,kind == 80 ? pc+1 : 0});
            stack.back().kept = true;
            if (!conditioned && kind != 66) {
                bits[op.m] = 0;
                if (stack.size() > 1) stack.back().kills.push_back(op.m);
            }
            if (conditioned) bits[guard] = 1;
        }
    }
    if (stack.size() != 1 || targets || conditions) throw std::logic_error("unbalanced reverse paid projection");
    reverse.erase(std::remove_if(reverse.begin(),reverse.end(),[](const MaskPaidStep &s){return s.gate.raw==255;}),reverse.end());
    std::reverse(reverse.begin(),reverse.end());
    std::fprintf(stderr,"mask price projection %zu trace steps %zu charges %llu paid upper bound\n",
                 reverse.size(),charges.size(),static_cast<unsigned long long>(total));
    return reverse;
}
