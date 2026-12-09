// SPDX-License-Identifier: Apache-2.0
// Find exact gate rewrites in the pinned parent outside its replaced arm.
#define NOMINMAX
#include <windows.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

using U = std::uint32_t;
using L = std::uint64_t;
using Cursor = std::array<L,6>;
constexpr L short_first = 177915680;
constexpr L short_last = 179492671;
constexpr U conditioned = 128;

struct Gate {
    U op=0,a=0,b=0,t=0,bit=0,cond=0;
    bool operator==(const Gate &) const = default;
};
static_assert(sizeof(Gate) == 24);

template<class T> T load(const char *p) {
    T result;
    std::memcpy(&result,p,sizeof(result));
    return result;
}

class Kmb {
    HANDLE file = INVALID_HANDLE_VALUE;
    HANDLE mapping = nullptr;
    const char *bytes = nullptr;
    std::array<const char *,12> plane{};
    Cursor consumed{};
    L length = 0;

    U next(int index, int cursor) {
        return load<U>(plane[index]+4*consumed[cursor]++);
    }

public:
    explicit Kmb(const char *path) {
        file = CreateFileA(path,GENERIC_READ,FILE_SHARE_READ,nullptr,OPEN_EXISTING,FILE_ATTRIBUTE_NORMAL,nullptr);
        if (file == INVALID_HANDLE_VALUE) throw std::runtime_error("cannot open parent KMB");
        LARGE_INTEGER file_size;
        if (!GetFileSizeEx(file,&file_size)) throw std::runtime_error("cannot read parent size");
        length = file_size.QuadPart;
        mapping = CreateFileMappingA(file,nullptr,PAGE_READONLY,0,0,nullptr);
        if (!mapping) throw std::runtime_error("cannot map parent KMB");
        bytes = static_cast<const char *>(MapViewOfFile(mapping,FILE_MAP_READ,0,0,0));
        if (!bytes) throw std::runtime_error("cannot view parent KMB");
        if (length < 104 || load<U>(bytes+16) != 2 || load<U>(bytes+20) != 889 ||
            load<L>(bytes+32) != 179493552 || load<L>(bytes+80) != 0)
            throw std::runtime_error("unexpected parent KMB interface");
        for (L off=104; off < length; ) {
            if (length-off < 16) throw std::runtime_error("truncated KMB packet");
            const L tag=load<L>(bytes+off), size=load<L>(bytes+off+8);
            off += 16;
            if (tag >= plane.size() || size > length-off) throw std::runtime_error("bad KMB packet");
            if (tag) plane[tag]=bytes+off;
            off += size;
        }
        for (int i=1;i<=11;++i) if (!plane[i]) throw std::runtime_error("missing KMB packet");
    }

    ~Kmb() {
        if (bytes) UnmapViewOfFile(bytes);
        if (mapping) CloseHandle(mapping);
        if (file != INVALID_HANDLE_VALUE) CloseHandle(file);
    }

    L count() const { return load<L>(bytes+32); }
    Cursor cursor() const { return consumed; }

    Gate read() {
        Gate g{static_cast<unsigned char>(plane[1][consumed[0]++])};
        const U base = g.op & 127;
        if ((g.op & 48) == 48) {
            const L i=consumed[1]++;
            g.a=load<U>(plane[2]+4*i); g.b=load<U>(plane[3]+4*i); g.t=load<U>(plane[4]+4*i);
        } else if ((g.op & 48) == 32) {
            const L i=consumed[2]++;
            g.a=load<U>(plane[5]+4*i); g.b=load<U>(plane[6]+4*i);
        } else if (g.op & 48) {
            g.a=next(7,3);
        }
        if ((g.op & 64) && base != 6 && base != 7) g.bit=next(8,4);
        if (g.op & conditioned) g.cond=next(9,5);
        return g;
    }
};

enum { neg=0, z=16, x=17, cz=32, cx=33, swap_op=34, ccz=48, ccx=49, cswap=50 };

bool supported(U op) {
    switch (op & 127) {
        case neg: case z: case x: case cz: case cx: case swap_op: case ccz: case ccx: case cswap:
            return true;
        default: return false;
    }
}

U paid(const Gate &gate) {
    const auto op = gate.op & 127;
    return op == ccx || op == ccz || op == cswap;
}

Gate canonical(Gate g) {
    const U kind = g.op & 127;
    if (kind==ccx || kind==cz || kind==swap_op) {
        if (g.a>g.b) std::swap(g.a,g.b);
    } else if (kind==ccz) {
        if (g.a>g.b) std::swap(g.a,g.b);
        if (g.b>g.t) std::swap(g.b,g.t);
        if (g.a>g.b) std::swap(g.a,g.b);
    } else if (kind==cswap && g.b>g.t) {
        std::swap(g.b,g.t);
    }
    return g;
}

constexpr U none = UINT32_MAX;
struct Access { std::array<U,3> reads; std::array<U,2> writes; };

Access access(const Gate &g) {
    switch (g.op & 127) {
        case neg: return {{none,none,none},{none,none}};
        case z: return {{g.a,none,none},{none,none}};
        case x: return {{none,none,none},{g.a,none}};
        case cz: return {{g.a,g.b,none},{none,none}};
        case cx: return {{g.a,none,none},{g.b,none}};
        case swap_op: return {{g.a,g.b,none},{g.a,g.b}};
        case ccz: return {{g.a,g.b,g.t},{none,none}};
        case ccx: return {{g.a,g.b,none},{g.t,none}};
        case cswap: return {{g.a,g.b,g.t},{g.b,g.t}};
        default: throw std::logic_error("access requested outside the reversible block");
    }
}

bool commute(const Access &a, const Gate &other) {
    const auto b = access(other);
    for (U q : a.writes)
        if (q != none && std::find(b.reads.begin(),b.reads.end(),q) != b.reads.end()) return false;
    for (U q : b.writes)
        if (q != none && std::find(a.reads.begin(),a.reads.end(),q) != a.reads.end()) return false;
    return true;
}

struct Replacement { bool found=false; bool cancel=false; Gate conjugate{}; };

Replacement combine(Gate a, Gate b) {
    if (a.op != b.op || a.cond != b.cond) return {};
    a=canonical(a); b=canonical(b);
    if (a == b) return {true,true,{}};
    const U kind = a.op & 127, new_op = cx | (a.op & conditioned);
    if (kind==ccx && a.a==b.a && a.b==b.b) return {true,false,{new_op,b.t,a.t,0,0,a.cond}};
    if ((kind==ccx && a.t==b.t) || kind==ccz) {
        const std::array<U,3> av{a.a,a.b,kind==ccz?a.t:none};
        const std::array<U,3> bv{b.a,b.b,kind==ccz?b.t:none};
        U left = none, right = none;
        int distinct=0;
        for (U q : av) if (std::find(bv.begin(),bv.end(),q)==bv.end()) { left=q; ++distinct; }
        for (U q : bv) if (std::find(av.begin(),av.end(),q)==av.end()) right=q;
        if (distinct==1) return {true,false,{new_op,left,right,0,0,a.cond}};
    }
    return {};
}

struct Totals { L patches=0, eliminated=0, paid_saved=0, removed_pairs=0, merged_pairs=0; };

void optimize_block(std::ofstream &out, const Cursor &first, const Cursor &last,
                    const std::vector<Gate> &block, Totals &totals) {
    if (block.size()<2) return;
    std::vector<Gate> result;
    result.reserve(block.size());
    L canceled=0, merged=0;
    for (const auto &current : block) {
        bool matched=false;
        const auto distance = paid(current) ? 96u : 8u;
        const auto limit = result.size()>distance ? result.size()-distance : 0;
        for (std::size_t i=result.size(); i>limit; ) {
            --i;
            const auto replace=combine(result[i],current);
            if (!replace.found) continue;
            const auto previous=access(result[i]);
            if (!std::all_of(result.begin()+i+1,result.end(),[&](const Gate &g){return commute(previous,g);}))
                continue;
            result.erase(result.begin()+i);
            if (replace.cancel) ++canceled;
            else {
                result.push_back(replace.conjugate);
                result.push_back(current);
                result.push_back(replace.conjugate);
                ++merged;
            }
            matched=true;
            break;
        }
        if (!matched) result.push_back(current);
    }
    if (!canceled && !merged) return;
    ++totals.patches;
    totals.removed_pairs+=canceled;
    totals.merged_pairs+=merged;
    totals.eliminated+=2*canceled;
    for (const auto &g:block) totals.paid_saved+=paid(g);
    for (const auto &g:result) totals.paid_saved-=paid(g);
    const L n=result.size();
    out.write(reinterpret_cast<const char *>(first.data()),sizeof(first));
    out.write(reinterpret_cast<const char *>(last.data()),sizeof(last));
    out.write(reinterpret_cast<const char *>(&n),sizeof(n));
    out.write(reinterpret_cast<const char *>(result.data()),n*sizeof(Gate));
}

int main(int argc, char **argv) try {
    if (argc != 3) throw std::runtime_error("usage: commute_gate_pairs RAW_PARENT PATCHES");
    Kmb tape(argv[1]);
    std::ofstream out(argv[2],std::ios::binary);
    if (!out) throw std::runtime_error("cannot write rewrite plan");
    out.write("GVREWR1\0",8);
    std::vector<Gate> block;
    block.reserve(256);
    Cursor first{};
    Totals totals;
    for (L pc=0; pc<tape.count(); ++pc) {
        const auto before=tape.cursor();
        const auto gate=tape.read();
        const bool eligible=(pc<short_first || pc>=short_last) && supported(gate.op);
        if (!eligible || block.size()==256) {
            optimize_block(out,first,before,block,totals);
            block.clear();
        }
        if (eligible) {
            if (block.empty()) first=before;
            block.push_back(gate);
        }
    }
    optimize_block(out,first,tape.cursor(),block,totals);
    if (!out) throw std::runtime_error("rewrite plan write failed");
    std::cout << "{\"patches\":" << totals.patches << ",\"canceled_pairs\":" << totals.removed_pairs
              << ",\"merged_paid_pairs\":" << totals.merged_pairs << ",\"paid_saved\":" << totals.paid_saved
              << ",\"operations_removed_by_cancellation\":" << totals.eliminated << "}\n";
    return 0;
} catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
