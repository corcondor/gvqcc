#include <algorithm>
#include <cstdint>
#include <cstring>
#include <fcntl.h>
#include <fstream>
#include <iostream>
#include <random>
#include <stdexcept>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

using Byte = uint8_t;
using Word = uint64_t;
template <class T> T read(const Byte* address) {
    T result;
    std::memcpy(&result, address, sizeof(T));
    return result;
}

int main(int argc, char** argv) {
    if (argc < 4 || argc > 5) throw std::runtime_error("usage: width_walk KMB seed response_prefix [initial_lanes.bin]");
    int fd = open(argv[1], O_RDONLY);
    struct stat statbuf {};
    if (fd < 0 || fstat(fd, &statbuf) != 0) throw std::runtime_error("cannot stat KMB");
    const auto p = static_cast<const Byte*>(mmap(nullptr, statbuf.st_size, PROT_READ, MAP_PRIVATE, fd, 0));
    if (p == MAP_FAILED) throw std::runtime_error("cannot map KMB");
    close(fd);
    if (read<uint32_t>(p+16) != 2) throw std::runtime_error("unsupported KMB version");
    const uint32_t width = read<uint32_t>(p+20);
    const uint32_t cbits = read<uint32_t>(p+24);
    const uint32_t registers = read<uint32_t>(p+28);
    const uint64_t num_ops = read<uint64_t>(p+32);
    std::vector<Word> q(width), b(cbits);
    std::mt19937_64 rng(std::stoull(argv[2]));
    auto header = p+104;
    for (uint32_t i=0; i<registers; ++i) {
        const auto length = read<uint64_t>(header+8);
        const auto name_len = read<uint32_t>(header+16);
        const auto num_entries = read<uint32_t>(header+20);
        const auto arr = header+24+name_len;
        for (uint32_t j=0; j<num_entries; ++j) {
            uint32_t operand = read<uint32_t>(arr+4*j);
            if (operand & 0x80000000) q.at(operand & 0x7fffffff) = rng();
            else b.at(operand) = rng();
        }
        header += 16+length;
    }
    if (argc == 5) {
        std::ifstream input(argv[4],std::ios::binary);
        input.read(reinterpret_cast<char*>(q.data()), q.size()*sizeof(Word));
        input.read(reinterpret_cast<char*>(b.data()), b.size()*sizeof(Word));
        if (!input || input.peek()!=std::ifstream::traits_type::eof()) throw std::runtime_error("initial lane file mismatch");
    }
    const Byte* packet[12] {};
    while (header < p+statbuf.st_size) {
        auto type = read<uint64_t>(header);
        auto length = read<uint64_t>(header+8);
        if (type > 11) throw std::runtime_error("unsupported packet");
        packet[type] = header+16;
        header += 16+length;
    }
    std::vector<std::pair<uint64_t, Word>> scopes;
    std::vector<int64_t> previous_q(width,-1), previous_b(cbits,-1);
    int64_t latest_scope_change=-1;
    const std::vector<uint64_t> probes{144701113,146008426,151152149,151847411};
    std::vector<std::vector<bool>> observed(probes.size(),std::vector<bool>(width));
    std::vector<unsigned> next_reset(probes.size());
    std::ofstream advances(std::string(argv[3])+".hmr");
    advances<<"start,end,q,b,current_scope,prev_q,prev_b\n";
    Word scope = ~Word(0);
    size_t counts[4] {}, count_b=0, count_guard=0;
    size_t support = 0, scoped_support = 0;
    const auto recount_scoped = [&]() {
        scoped_support = std::count_if(q.begin(),q.end(),[&](Word w) { return (w&scope)!=0; });
    };
    const auto change = [&](uint32_t target, Word updated, Word guard) {
        const Word before=q[target];
        const Word after=(before&~guard)|(updated&guard);
        support += ((after!=0)-(before!=0));
        scoped_support += (((after&scope)!=0)-((before&scope)!=0));
        q[target]=after;
    };
    support=std::count_if(q.begin(),q.end(),[](Word w) { return w!=0; });
    recount_scoped();

    uint64_t maximum_count=0, maximum_scoped_count=0, interval_begin=0;
    bool in_interval=false;
    std::ofstream report(std::string(argv[3])+".intervals");
    for (uint64_t k=0; k<num_ops; ++k) {
        if (support == width) ++maximum_count;
        if (scoped_support == width) ++maximum_scoped_count;
        if (support >= width-1 && !in_interval) {
            in_interval=true;
            interval_begin=k;
        } else if (support < width-1 && in_interval) {
            report << interval_begin << '\t' << k << '\n';
            in_interval=false;
        }
        const auto opcode = packet[1][k], base=Byte(opcode&127);
        Word mask=scope;
        if (opcode&128) {
            auto control=read<uint32_t>(packet[9]+4*count_guard++);
            mask &= b[control];
            previous_b[control]=k;
        }
        const auto qubit_count = (opcode>>4)&3;
        const size_t index=counts[qubit_count]++;
        const auto get = [&](unsigned n) {
            unsigned first = qubit_count==3 ? 2 : qubit_count==2 ? 5 : 7;
            return read<uint32_t>(packet[first+n]+4*index);
        };
        uint32_t bit=0;
        if (opcode&64) bit=read<uint32_t>(packet[8]+4*count_b++);
        if (opcode==0x50) {
            auto lane=get(0);
            auto earliest=std::max({latest_scope_change,previous_q[lane],previous_b[bit]})+1;
            if(earliest+8<static_cast<int64_t>(k)) {
                const auto lexical_scope=scopes.empty()?-1:static_cast<int64_t>(scopes.back().first);
                advances<<earliest<<","<<k<<","<<lane<<","<<bit<<","<<lexical_scope<<","<<previous_q[lane]<<","<<previous_b[bit]<<"\n";
            }
        }
        if (opcode&64) previous_b[bit]=k;
        for(size_t operand=0;operand<qubit_count;++operand) {
            const auto lane=get(operand);
            previous_q[lane]=k;
            const bool diagonal=base==0x10||base==0x13||base==0x20||base==0x30;
            if(diagonal||k<probes.front()) continue;
            for(size_t i=0;i<probes.size()&&probes[i]<=k;++i) {
                if(observed[i][lane]) continue;
                observed[i][lane]=true;
                next_reset[i] += base==0x12 || base==0x50;
            }
        }
        if (opcode==0x81) {
            latest_scope_change=k;
            scopes.push_back({k,scope});
            scope=mask;
            recount_scoped();
            continue;
        }
        if (opcode==0x01) {
            if (scopes.empty()) throw std::runtime_error("unbalanced scope");
            latest_scope_change=k;
            scope=scopes.back().second;
            scopes.pop_back();
            recount_scoped();
            continue;
        }
        switch (base) {
            case 0x11: { auto a=get(0); change(a,~q[a],mask); break; }
            case 0x12: { change(get(0),0,mask); break; }
            case 0x50: { b[bit]=(b[bit]&~mask)|(rng()&mask); change(get(0),0,mask); break; }
            case 0x21: { auto a=get(0),d=get(1); change(d,q[a]^q[d],mask); break; }
            case 0x22: { auto a=get(0),d=get(1); auto x=q[a]; change(a,q[d],mask); change(d,x,mask); break; }
            case 0x31: { auto a=get(0),c=get(1),d=get(2); change(d,q[d]^(q[a]&q[c]),mask); break; }
            case 0x32: {
                auto a=get(0),c=get(1),d=get(2); auto x=q[c], y=q[d];
                change(c,y,mask&q[a]); change(d,x,mask&q[a]); break;
            }
            case 0x40: b[bit]&=~mask; break;
            case 0x41: b[bit]|=mask; break;
            case 0x42: b[bit]^=mask; break;
            // Phase-only and annotations are ignored in data tracking.
            case 0x00: case 0x06: case 0x07: case 0x10: case 0x13: case 0x17:
            case 0x20: case 0x30: case 0x47: break;
            default: throw std::runtime_error("unsupported operation type");
        }
    }
    if(in_interval) report << interval_begin << '\t' << num_ops << '\n';
    std::cout<<width<<" "<<num_ops<<" "<<maximum_count<<" "<<maximum_scoped_count<<"\n";
    for(size_t i=0;i<probes.size();++i) {
        std::cout<<probes[i]<<" "<<next_reset[i]<<" "<<std::count(observed[i].begin(),observed[i].end(),false)<<"\n";
    }
}
