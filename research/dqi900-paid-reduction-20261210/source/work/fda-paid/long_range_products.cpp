#include "../dqi-315072/kmb.hpp"

#include <cstdio>
#include <string>

namespace {

struct Condition {
    U scope = 0, generation = 0;
    I address = 0;
    bool guarded = false;
    bool operator==(const Condition&) const = default;
};

struct Use {
    U pc = 0;
    Condition when{};
    Op op{};
};

struct Write {
    U pc = 0, previous = 0;
    Condition when{};
    Op op{};
};

class Products {
    I width;
    std::vector<U> read, bits;
    std::vector<Write> writes;
    std::vector<Use> cnot, control_target, controls, diagonals;
    std::vector<U> stack;
    FILE* out;
    U emitted = 0, free_sites = 0, paid_sites = 0;

    std::size_t key(I a,I b) const { return std::size_t(a)*width+b; }

    void record(const char* mode, const Use& earlier, U now, I a, I b, I t, I extra, unsigned gain) {
        if (!gain && now - earlier.pc < 2) return;
        ++emitted;
        if (gain) ++paid_sites;
        else ++free_sites;
        std::fprintf(out,"%s %llu %llu %u %u %u %u %u\n",mode,
                     earlier.pc-1,now-1,a,b,t,extra,gain);
    }

    bool safe_target(I target, U first) const { return read[target] < first; }
    bool straight(I wire, U first) const { return writes[wire].pc < first; }

    bool changed_once(I wire, I avoid, U first, const Condition& when, I& extra, bool& constant) const {
        const auto& w = writes[wire];
        if (w.pc <= first || w.previous >= first || w.when.scope != when.scope || w.when.guarded) return false;
        if (w.op.code() == 17) {
            constant = true;
            extra = 0;
            return true;
        }
        if (w.op.code() != 33 || w.op.a == avoid || !straight(w.op.a,w.pc)) return false;
        constant = false;
        extra = w.op.a;
        return true;
    }

    void single_control(U pc, const Op& op, const Condition& when) {
        auto& old = cnot[key(op.a,op.b)];
        if (old.pc && old.when == when && safe_target(op.b,old.pc)) {
            if (straight(op.a,old.pc)) {
                record("dropCX",old,pc,op.a,op.b,0,0,0);
            } else {
                I addend;
                bool constant;
                if (changed_once(op.a,op.b,old.pc,when,addend,constant)) {
                    record(constant ? "cxToX" : "cxDelta",old,pc,op.a,op.b,0,addend,0);
                }
            }
        }
        old = {pc,when,op};
    }

    void toffoli(U pc, const Op& op, const Condition& when) {
        if (op.a == op.b || op.a == op.t || op.b == op.t) return;
        const auto [a,b] = std::minmax(op.a,op.b);
        auto& twin = controls[key(a,b)];
        if (twin.pc && twin.when == when && safe_target(twin.op.t,twin.pc)) {
            if (straight(a,twin.pc) && straight(b,twin.pc)) {
                record(twin.op.t == op.t ? "dropCCX" : "fanout",twin,pc,op.a,op.b,op.t,twin.op.t,
                       twin.op.t == op.t ? 2u : 1u);
            } else if (twin.op.t == op.t) {
                for (const auto shared : {a,b}) {
                    const auto other = shared == a ? b : a;
                    I addend;
                    bool constant;
                    if (straight(shared,twin.pc) && changed_once(other,op.t,twin.pc,when,addend,constant)) {
                        record(constant ? "ccxToCX" : "ccxDelta",twin,pc,shared,other,op.t,addend,
                               constant || shared == addend ? 2u : 1u);
                    }
                }
            }
        }
        twin = {pc,when,op};
        for (const auto common : {op.a,op.b}) {
            const auto other = common == op.a ? op.b : op.a;
            auto& old = control_target[key(common,op.t)];
            if (old.pc && old.when == when && safe_target(op.t,old.pc) && straight(common,old.pc)) {
                const auto earlier_other = old.op.a == common ? old.op.b : old.op.a;
                if (earlier_other != other && straight(earlier_other,old.pc)) {
                    record("combineCCX",old,pc,common,other,op.t,earlier_other,1);
                }
            }
            old = {pc,when,op};
        }
    }

    void phase(U pc, const Op& op, const Condition& when) {
        const I args[] = {op.a,op.b,op.t};
        if (op.a == op.b || op.a == op.t || op.b == op.t) return;
        for (int i=0; i<3; ++i) {
            const auto a = args[(i+1)%3], b = args[(i+2)%3], other = args[i];
            const auto [lo,hi] = std::minmax(a,b);
            auto& old = diagonals[key(lo,hi)];
            if (old.pc && old.when == when && straight(a,old.pc) && straight(b,old.pc)) {
                const I first = old.op.a != a && old.op.a != b ? old.op.a :
                                old.op.b != a && old.op.b != b ? old.op.b : old.op.t;
                if (straight(first,old.pc)) {
                    record(first == other ? "dropCCZ" : "combineCCZ",old,pc,a,b,other,first,
                           first == other ? 2u : 1u);
                } else if (first == other) {
                    I addend;
                    bool constant;
                    if (changed_once(other,UINT32_MAX,old.pc,when,addend,constant)) {
                        record(constant ? "cczToCZ" : "cczDelta",old,pc,a,b,other,addend,
                               constant || a == addend || b == addend ? 2u : 1u);
                    }
                }
            }
            old = {pc,when,op};
        }
    }

public:
    Products(I q,I classical,FILE* result):width(q),read(q),bits(classical),writes(q),
        cnot(std::size_t(q)*q),control_target(cnot.size()),controls(cnot.size()),diagonals(cnot.size()),
        stack{0},out(result) {}

    void visit(U pc, const Op& op) {
        ++pc;
        const auto code = op.code();
        if (code == 1) {
            if (op.cond()) stack.push_back(pc);
            else {
                if (stack.size() == 1) throw std::logic_error("unbalanced branch");
                stack.pop_back();
            }
            return;
        }
        const Condition when{stack.back(),op.cond() ? bits.at(op.c&0x7fffffff) : 0,op.c,op.cond()};
        auto change = [&](I target) {
            writes[target] = {pc,writes[target].pc,when,op};
        };
        switch (code) {
        case 0: break;
        case 16: read[op.a]=pc; break;
        case 17: change(op.a); break;
        case 18: read[op.a]=pc; change(op.a); break;
        case 32: read[op.a]=read[op.b]=pc; break;
        case 33:
            if (op.a != op.b) single_control(pc,op,when);
            read[op.a]=pc; change(op.b);
            break;
        case 34: read[op.a]=read[op.b]=pc; change(op.a); change(op.b); break;
        case 48: phase(pc,op,when); read[op.a]=read[op.b]=read[op.t]=pc; break;
        case 49: toffoli(pc,op,when); read[op.a]=read[op.b]=pc; change(op.t); break;
        case 50:
            read[op.a]=read[op.b]=read[op.t]=pc; change(op.b); change(op.t);
            break;
        case 64: case 65: case 66: bits.at(op.m)=pc; break;
        case 80: read[op.a]=pc; change(op.a); bits.at(op.m)=pc; break;
        default: throw std::logic_error("unknown operation "+std::to_string(op.raw));
        }
    }

    void report(U instructions) const {
        if (stack.size()!=1) throw std::logic_error("unbalanced branch at end");
        std::fprintf(stderr,"Scanned %llu instructions, %llu paid and %llu Clifford candidates.\n",
                     instructions,paid_sites,free_sites);
    }
};

Op next_op(std::array<const unsigned char*,9>& lane) {
    Op op{*lane[0]++};
    const auto take = [&](int i) {
        I value;
        std::memcpy(&value,lane[i],4);
        lane[i]+=4;
        return value;
    };
    switch (op.arity()) {
    case 1: op.a=take(6); break;
    case 2: op.a=take(4); op.b=take(5); break;
    case 3: op.a=take(1); op.b=take(2); op.t=take(3); break;
    }
    if (op.raw&64) op.m=take(7);
    if (op.raw&128) op.c=take(8);
    return op;
}

}

extern "C" __declspec(dllexport) int scan_products(const unsigned char* const* data, const U* bytes,
                                                    I width, I bits, const wchar_t* path) try {
    const auto output = _wfopen(path,L"w");
    if (!output) throw std::logic_error("cannot open scan output");
    try {
        std::array<const unsigned char*,9> lane;
        std::copy_n(data,9,lane.begin());
        Products compiler(width,bits,output);
        for (U pc=0;pc<bytes[0];++pc) compiler.visit(pc,next_op(lane));
        for (int i=0;i<9;++i) if (lane[i] != data[i]+bytes[i]) throw std::logic_error("lane lengths differ");
        compiler.report(bytes[0]);
    } catch (...) {
        std::fclose(output);
        throw;
    }
    return std::fclose(output) == 0 ? 0 : 1;
} catch(const std::exception& error) {
    std::fprintf(stderr,"%s\n",error.what());
    return 1;
}

#ifndef PRODUCT_DLL
int main(int argc, char** argv) try {
    if (argc!=2) return 2;
    KMB tape(argv[1]);
    Products compiler(tape.Q,tape.B,stdout);
    for (U pc=0;pc<tape.N;++pc) compiler.visit(pc,tape.next(pc));
    tape.check();
    compiler.report(tape.N);
} catch(const std::exception& error) {
    std::fprintf(stderr,"%s\n",error.what());
    return 1;
}
#endif
