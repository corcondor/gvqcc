// Locate large signed-conjunction macros and prove clean work wires at entry.
#include "../dqi-315072/kmb.hpp"
#include <array>
#include <bitset>
#include <iostream>

namespace {
constexpr I width = 900;
constexpr std::size_t window = 896;
using State = std::array<uint8_t, width>;

uint8_t agree(uint8_t a, uint8_t b) { return a == b ? a : 2; }
uint8_t toggle(uint8_t a, uint8_t b) { return a < 2 && b < 2 ? a ^ b : 2; }
uint8_t product(uint8_t a, uint8_t b) { return !a || !b ? 0 : a == 1 && b == 1 ? 1 : 2; }

State input_state(const KMB& tape) {
    State result{};
    for (U pos = 104; pos < tape.size;) {
        const U tag = rd(tape.p + pos), count = rd(tape.p + pos+8);
        pos += 16;
        if (tag != 0) break;
        I name_size, size;
        std::memcpy(&name_size, tape.p + pos, 4);
        std::memcpy(&size, tape.p + pos+4, 4);
        if (tape.p[pos+8] == 'S') {
            for (I j = 0; j < size; ++j) {
                I address;
                std::memcpy(&address, tape.p+pos+8+name_size+4*j, 4);
                if (!(address >> 31)) throw std::logic_error("syndrome must be quantum");
                result.at(address & 0x7fffffff) = 2;
            }
        }
        pos += count;
    }
    return result;
}

std::bitset<width> flipped(const std::array<Op,window>& tape, U begin, U end) {
    std::bitset<width> keys;
    for (U p = begin; p < end; ++p) keys.flip(tape[p % window].a);
    return keys;
}
}

int main(int argc,char** argv) {
    if (argc != 2) return 2;
    KMB head(argv[1]), following(argv[1]);
    State state = input_state(head);
    std::vector<State> frames;
    std::array<Op,window> look{};
    U future = 0, probes = 0;
    for (U pc = 0; pc < head.N; ++pc) {
        const auto op = head.next(pc);
        if (op.raw == 17) {
            while (future < std::min(head.N,pc+window)) {
                look[future % window] = following.next(future);
                ++future;
            }
            U x_end = pc;
            while (x_end < future && look[x_end % window].raw == 17) ++x_end;
            if (x_end-pc >= 17 && x_end-pc <= 36) {
                const auto keys = flipped(look, pc, x_end);
                if (keys.count() == x_end-pc) {
                    ++probes;
                    unsigned bare_paid = 0, conditional_paid = 0, hmr = 0;
                    for (U end = x_end; end < future; ++end) {
                        const auto g = look[end % window];
                        const auto base = g.code();
                        if (g.raw == 17 && end + keys.count() <= future && hmr && bare_paid >= 12) {
                            U stop = end;
                            while (stop < future && look[stop % window].raw == 17) ++stop;
                            if (stop-end == keys.count() && flipped(look,end,stop) == keys) {
                                std::cout << pc << ' ' << stop << ' ' << keys.count() << ' ' << bare_paid << ' '
                                          << conditional_paid << ' ' << hmr << " clean";
                                for (I q = 0; q < width; ++q) if (state[q] == 0 && !keys.test(q)) std::cout << ' ' << q;
                                std::cout << '\n';
                            }
                        }
                        if (g.paid()) (g.cond() ? conditional_paid : bare_paid)++;
                        hmr += base == 80;
                        if (base != 1 && base != 16 && base != 17 && base != 32 && base != 48 && base != 49 &&
                            base != 80 && base != 34 && (base < 64 || base > 66)) break;
                    }
                }
            }
        }
        if (op.code() == 1) {
            if (op.cond()) frames.push_back(state);
            else {
                if (frames.empty()) throw std::logic_error("unbalanced body scope");
                for (I j = 0; j < width; ++j) state[j] = agree(state[j], frames.back()[j]);
                frames.pop_back();
            }
            continue;
        }
        const auto write = [&](I q, uint8_t value) { state[q] = op.cond() ? agree(state[q],value) : value; };
        const auto a = op.a, b = op.b, t = op.t;
        switch (op.code()) {
            case 17: write(a,toggle(state[a],1)); break;
            case 18: case 80: write(a,0); break;
            case 33: write(b,toggle(state[a],state[b])); break;
            case 34: { const auto old_a = state[a]; write(a,state[b]); write(b,old_a); break; }
            case 49: write(t,toggle(state[t],product(state[a],state[b]))); break;
            case 50: {
                if (state[a] == 0) break;
                const auto x = state[b], y = state[t];
                write(b,state[a] == 1 ? y : agree(x,y));
                write(t,state[a] == 1 ? x : agree(x,y));
                break;
            }
            case 0: case 6: case 7: case 16: case 20: case 32: case 48: case 64: case 65: case 66: break;
            default: state.fill(2); break;
        }
    }
    head.check();
    if (!frames.empty()) throw std::logic_error("unbalanced body scope");
    std::cerr << "large signed conjunction probes " << probes << '\n';
}
