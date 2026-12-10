// SPDX-License-Identifier: Apache-2.0
// Trace computational-basis restoration along the all-zero HMR branch.
// This is a diagnostic of gate dependencies, separate from Native scoring.
#include "kmb_port.hpp"

namespace {
using namespace kmb;
constexpr Word syndrome = 840;
constexpr Word masks = 49140;
constexpr Size first_erase = 100416453;
constexpr Size first_reuse = 100417447;
constexpr std::array<Word, 12> erased_word{44,379,97,86,306,113,108,405,46,265,381,394};
constexpr std::array<Word, 12> erase_coins{51453,51440,51439,51450,51436,51448,51449,51458,51457,51444,51443,49202};

using State = std::vector<uint8_t>;

bool differs(uint8_t bits) { return bits == 1 || bits == 2; }

struct Result {
    State syndrome_output;
    std::vector<Word> quantum_differences;
    Size first_collision;
    Size final_differences;
    Word erased;
    int opcode;
    std::array<unsigned, 2> erased_value{}, erased_expression{};
};

// Classify isolated, directly controlled HMR debts. Any coin used in
// classical mixing, data motion, or a condition scope is excluded.
struct DebtAudit {
    struct Coin {
        Size pc;
        Word wire, bit;
        bool residual, mixed = false;
        Size uses = 0, last_phase = 0;
        int last_phase_type = 0;
    };
    std::vector<Coin> seen;
    std::vector<Size> last;
    explicit DebtAudit(Word bits) : last(bits,~Size(0)) {}

    void observe(Size pc, Gate g, const State& q, bool active, bool enabled) {
        auto current = [&](Word bit) { return last[bit] != ~Size(0); };
        const bool reads_coin = g.conditional() && current(g.condition);
        if (reads_coin && active) {
            auto& old = seen[last[g.condition]];
            const int op = g.type();
            if (op == 16 || op == 32 || op == 48) {
                bool applies = q[g.a]&1;
                if (op != 16) applies &= q[g.b]&1;
                if (op == 48) applies &= q[g.target]&1;
                old.residual ^= applies;
                ++old.uses;
                old.last_phase = pc;
                old.last_phase_type = op;
            } else {
                old.mixed = true;
            }
        }
        if (!enabled) return;
        switch (g.type()) {
            case 64: case 65:
                last[g.bit] = ~Size(0);
                break;
            case 66:
                if (current(g.bit)) seen[last[g.bit]].mixed = true;
                break;
            case 80:
                last[g.bit] = seen.size();
                seen.push_back({pc,g.a,g.bit,bool(q[g.a]&1)});
                break;
        }
    }

    void print() const {
        Size direct = 0, mismatch = 0, before_mark = 0, first = ~Size(0);
        for (const auto& coin : seen) if (coin.uses && !coin.mixed) {
            ++direct;
            if (!coin.residual) continue;
            if (mismatch == 0) first = coin.pc;
            before_mark += coin.pc < 80475328;
            ++mismatch;
        }
        std::cout << "{\"hmr_total\":" << seen.size() << ",\"direct_coin_debts\":" << direct
                  << ",\"mismatches\":" << mismatch << ",\"before_phase_scan\":" << before_mark
                  << ",\"first_mismatch_pc\":";
        if (mismatch) std::cout << first;
        else std::cout << "null";
        std::cout << ",\"first_mismatches\":[";
        int n = 0;
        for (const auto& coin : seen) if (coin.uses && !coin.mixed && coin.residual && n < 24) {
            if (n++) std::cout << ',';
            std::cout << '[' << coin.pc << ',' << coin.wire << ',' << coin.bit << ',' << coin.uses
                      << ',' << coin.last_phase << ',' << coin.last_phase_type << ']';
        }
        std::cout << "]}\n";
    }
};

Result trace(const Tape& tape, const State& input, const State& second, const State& mask,
             bool xor_erase, DebtAudit* audit = nullptr) {
    State q(tape.qubits), b(tape.bits);
    Size differences = 0;
    for (Word i = 0; i < syndrome; ++i) {
        q[i] = input[i] | (second[i] << 1);
        differences += differs(q[i]);
    }
    for (Word i = 0; i < masks; ++i) b[i] = uint8_t(3*mask[i]);
    auto assign = [&](uint8_t& destination, uint8_t value) {
        differences += differs(value);
        differences -= differs(destination);
        destination = value;
    };
    std::vector<uint8_t> scopes;
    uint8_t active = 3;
    Result result{{}, {}, ~Size(0), 0, 0, 0};
    Reader reader(tape);
    for (Size pc = 0; pc < tape.count[0]; ++pc) {
        Gate g = reader.next();
        if (xor_erase && pc >= first_erase && pc < first_reuse) {
            if (pc < first_erase+erased_word.size()) {
                const Size i = pc-first_erase;
                require(g.op == 80 && g.a == erased_word[i] && g.bit == erase_coins[i],
                        "changed restoration word");
                continue;
            }
            if (g.conditional()) {
                auto found = std::find(erase_coins.begin(),erase_coins.end(),g.condition);
                if (found != erase_coins.end()) {
                    require(g.op == 160, "erasure coin read outside its phase debt");
                    g = {49,g.a,g.b,erased_word[size_t(found-erase_coins.begin())]};
                }
            }
        }
        const auto before = differences;
        if (audit) audit->observe(pc,g,q,active&1,(active & (g.conditional() ? b[g.condition] : 3))&1);
        if (g.op == 129) {
            scopes.push_back(active);
            active &= b[g.condition];
            continue;
        }
        if (g.op == 1) {
            require(!scopes.empty(), "unmatched condition");
            active = scopes.back();
            scopes.pop_back();
            continue;
        }
        const uint8_t c = g.conditional() ? active & b[g.condition] : active;
        if (!xor_erase && pc >= first_erase && pc < first_erase + erased_word.size()) {
            const auto j = pc - first_erase;
            require(g.op == 80 && g.a == erased_word[j] && g.bit == erase_coins[j],
                    "changed restoration word");
            for (unsigned state = 0; state < 2; ++state)
                result.erased_value[state] |= ((q[g.a] >> state) & 1) << j;
        }
        if (pc >= first_erase + erased_word.size() && pc < first_reuse && g.op == 160) {
            const auto coin = std::find(erase_coins.begin(),erase_coins.end(),g.condition);
            if (coin != erase_coins.end()) {
                const auto j = std::distance(erase_coins.begin(),coin);
                for (unsigned state = 0; state < 2; ++state)
                    result.erased_expression[state] ^= (((active & q[g.a] & q[g.b]) >> state) & 1) << j;
            }
        }
        auto flip = [&](uint8_t& out, uint8_t flag) { assign(out, out^(flag&c)); };
        auto exchange = [&](Word left, Word right, uint8_t flag) {
            const uint8_t difference = (q[left]^q[right]) & flag;
            flip(q[left],difference);
            flip(q[right],difference);
        };
        switch (g.type()) {
            case 17: flip(q[g.a],3); break;
            case 18: flip(q[g.a],q[g.a]); break;
            case 33: flip(q[g.b],q[g.a]); break;
            case 34: exchange(g.a,g.b,3); break;
            case 49: flip(q[g.target],q[g.a]&q[g.b]); break;
            case 50: exchange(g.b,g.target,q[g.a]); break;
            case 64: flip(b[g.bit],b[g.bit]); break;
            case 65: flip(b[g.bit],b[g.bit]^3); break;
            case 66: flip(b[g.bit],3); break;
            case 80: flip(q[g.a],q[g.a]); flip(b[g.bit],b[g.bit]); break;
        }
        if (before && !differences && result.first_collision == ~Size(0)) {
            result.first_collision = pc;
            result.erased = g.type() == 80 || g.type() == 18 ? g.a : g.bit;
            result.opcode = g.type();
        }
    }
    require(scopes.empty(),"unclosed condition");
    for (Word i = 0; i < syndrome; ++i) result.syndrome_output.push_back(q[i]&1);
    for (Word i = 0; i < tape.qubits; ++i)
        if (differs(q[i])) result.quantum_differences.push_back(i);
    result.final_differences = differences;
    return result;
}
}  // namespace

int main(int argc, char** argv) try {
    if (argc < 3) throw std::runtime_error("usage: trace_restore_collapse BODY.kmb [--xor-erase|--audit-debts] INPUT.bin...");
    const Tape tape(argv[1]);
    require(tape.qubits == 889 && tape.count[0] == 105235492,"expected the pinned fcd90b54 body");
    const bool xor_erase = std::string(argv[2]) == "--xor-erase";
    const bool audit_debts = std::string(argv[2]) == "--audit-debts";
    const int first = xor_erase || audit_debts ? 3 : 2;
    for (int i = first; i < argc; ++i) {
        std::ifstream stream(argv[i],std::ios::binary);
        State input(syndrome), mask(masks);
        stream.read(reinterpret_cast<char*>(input.data()),input.size());
        stream.read(reinterpret_cast<char*>(mask.data()),mask.size());
        require(bool(stream) && stream.peek() == EOF,"wrong diagnosis fixture ABI");
        require(std::all_of(input.begin(),input.end(),[](auto x){return x<2;}) &&
                std::all_of(mask.begin(),mask.end(),[](auto x){return x<2;}),"fixture is not bits");
        if (audit_debts) {
            DebtAudit audit(tape.bits);
            trace(tape,input,input,mask,false,&audit);
            audit.print();
            continue;
        }
        const auto wrong = trace(tape,input,input,mask,xor_erase).syndrome_output;
        if (wrong == input) {
            std::cout << "{\"fixture\":" << i-first << ",\"wrong_bits\":0}\n";
            continue;
        }
        const auto repeat = trace(tape,input,wrong,mask,xor_erase);
        size_t changed = 0;
        for (Word k = 0; k < syndrome; ++k) changed += input[k] != wrong[k];
        std::cout << "{\"fixture\":" << i-first << ",\"wrong_bits\":" << changed
                  << ",\"first_equal_full_state_pc\":";
        if (repeat.first_collision != ~Size(0)) {
            std::cout << repeat.first_collision << ",\"erased_wire\":" << repeat.erased
                      << ",\"opcode\":" << repeat.opcode;
        } else {
            std::cout << "null";
        }
        std::cout << ",\"final_value_differences\":" << repeat.final_differences << ",\"difference_wires\":[";
        for (size_t j = 0; j < repeat.quantum_differences.size(); ++j)
            std::cout << (j ? "," : "") << repeat.quantum_differences[j];
        std::cout << "],\"erased_word\":[" << repeat.erased_value[0] << ',' << repeat.erased_value[1]
                  << "],\"formula_from_cz_debt\":[" << repeat.erased_expression[0] << ','
                  << repeat.erased_expression[1] << "],\"delta\":[";
        for (Word word = 0; word < 70; ++word) {
            int x = 0;
            for (Word bit = 0; bit < 12; ++bit)
                x |= int(input[12*word+bit]^wrong[12*word+bit]) << bit;
            std::cout << (word ? "," : "") << x;
        }
        std::cout << "]}\n" << std::flush;
    }
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
