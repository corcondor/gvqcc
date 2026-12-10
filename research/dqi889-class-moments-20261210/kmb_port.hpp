// SPDX-License-Identifier: Apache-2.0
#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#else
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

namespace kmb {
using Word = uint32_t;
using Size = uint64_t;
using Counts = std::array<Size, 9>;

inline void require(bool condition, const char* reason) {
    if (!condition) throw std::runtime_error(reason);
}

class Mapping {
public:
    Mapping(const std::filesystem::path& path, Size capacity = 0) {
        const bool writing = capacity != 0;
#ifdef _WIN32
        auto file = CreateFileW(path.c_str(), writing ? GENERIC_READ | GENERIC_WRITE : GENERIC_READ,
                                FILE_SHARE_READ, nullptr, writing ? CREATE_NEW : OPEN_EXISTING,
                                FILE_ATTRIBUTE_NORMAL, nullptr);
        require(file != INVALID_HANDLE_VALUE, "failed to open KMB");
        LARGE_INTEGER length{};
        const bool sized = GetFileSizeEx(file, &length) != 0;
        size = writing ? capacity : Size(length.QuadPart);
        auto mapping = sized && size ? CreateFileMappingW(file, nullptr, writing ? PAGE_READWRITE : PAGE_READONLY,
                                                           DWORD(size >> 32), DWORD(size), nullptr) : nullptr;
        CloseHandle(file);
        require(mapping, "failed to create KMB file mapping");
        data = static_cast<char*>(MapViewOfFile(mapping, writing ? FILE_MAP_WRITE : FILE_MAP_READ, 0, 0, 0));
        CloseHandle(mapping);
        require(data, "failed to map KMB");
#else
        int file = open(path.c_str(), writing ? O_RDWR | O_CREAT | O_EXCL : O_RDONLY, 0644);
        require(file >= 0, "failed to open KMB");
        struct stat info{};
        const bool sized = writing ? ftruncate(file, capacity) == 0 : fstat(file, &info) == 0;
        size = writing ? capacity : Size(info.st_size);
        void* view = sized && size
            ? mmap(nullptr, size, writing ? PROT_READ | PROT_WRITE : PROT_READ, MAP_SHARED, file, 0) : MAP_FAILED;
        close(file);
        require(view != MAP_FAILED, "failed to map KMB");
        data = static_cast<char*>(view);
#endif
    }

    Mapping(const Mapping&) = delete;
    Mapping& operator=(const Mapping&) = delete;

    ~Mapping() {
#ifdef _WIN32
        UnmapViewOfFile(data);
#else
        munmap(data, size);
#endif
    }

    void flush() const {
#ifdef _WIN32
        require(FlushViewOfFile(data, 0) != 0, "failed to flush KMB");
#else
        require(msync(data, size, MS_SYNC) == 0, "failed to flush KMB");
#endif
    }

    char* data = nullptr;
    Size size = 0;
};

template <class T>
T read(const char* src) {
    T result;
    std::memcpy(&result, src, sizeof(result));
    return result;
}

template <class T>
void put(char*& dest, T value) {
    std::memcpy(dest, &value, sizeof(value));
    dest += sizeof(value);
}

struct Gate {
    uint8_t op = 0;
    Word a = 0, b = 0, target = 0, bit = 0, condition = 0;

    int type() const { return op & 127; }
    int arity() const { return (op & 48) >> 4; }
    bool has_bit() const { return (op & 64) && type() != 6 && type() != 7; }
    bool conditional() const { return op & 128; }
    bool paid() const { return type() == 48 || type() == 49 || type() == 50; }
};

using Code = std::vector<Gate>;
constexpr std::array<Size, 10> column_sizes(const Counts& c) {
    return {0, c[0], 4*c[1], 4*c[1], 4*c[1], 4*c[2], 4*c[2], 4*c[3], 4*c[4], 4*c[5]};
}

inline void tally(Counts& counts, Gate g, int delta) {
    counts[0] += delta;
    if (g.arity()) counts[4-g.arity()] += delta;
    if (g.has_bit()) counts[4] += delta;
    if (g.conditional()) counts[5] += delta;
}

struct Tape {
    explicit Tape(const std::filesystem::path& path) : file(path) {
        constexpr unsigned char magic[] = {0xd7,0x50,0xc7,0xd5,0xc3,0x29,0xd3,0x26,0xe3,0xcc,0x9f,0x68,0x34,0xf2,0xb8,0xbf};
        const char* data = file.data;
        require(file.size >= 104 && std::memcmp(data, magic, 16) == 0 && read<Word>(data + 16) == 2, "expected KMB v2");
        qubits = read<Word>(data + 20);
        bits = read<Word>(data + 24);
        auto registers = read<Word>(data + 28);
        std::memcpy(count.data(), data + 32, 72);
        require(!(count[6] || count[7] || count[8]), "unexpected rotation, parameter, or informational data");
        auto lengths = column_sizes(count);
        Size offset = 104;
        auto packet = [&](Size expected) {
            require(file.size - offset >= 16, "truncated packet header");
            auto type = read<Size>(data + offset);
            auto length = read<Size>(data + offset + 8);
            offset += 16;
            require(type == expected && length <= file.size - offset, "invalid KMB packet");
            offset += length;
            return length;
        };
        for (Word j = 0; j < registers; ++j) packet(0);
        registers_end = offset;
        for (Size j = 1; j <= 9; ++j) {
            auto length = packet(j);
            require(length == lengths[j], "KMB plane size differs from header");
            columns[j] = data + offset - length;
        }
        suffix = offset;
        require(packet(10) == 0 && packet(11) == 8 && offset == file.size && read<Size>(data + offset - 8) == 0,
                "unexpected KMB footer");
    }

    Mapping file;
    Word qubits = 0, bits = 0;
    Size registers_end = 0, suffix = 0;
    Counts count{};
    std::array<const char*, 10> columns{};
};

struct Reader {
    explicit Reader(const Tape& tape) : cursor(tape.columns) {}

    Gate next() {
        Gate g{uint8_t(*cursor[1]++)};
        auto word = [&](int column) {
            auto v = read<Word>(cursor[column]);
            cursor[column] += 4;
            return v;
        };
        if (g.arity() == 3) { g.a = word(2); g.b = word(3); g.target = word(4); }
        if (g.arity() == 2) { g.a = word(5); g.b = word(6); }
        if (g.arity() == 1) g.a = word(7);
        if (g.has_bit()) g.bit = word(8);
        if (g.conditional()) g.condition = word(9);
        return g;
    }

    std::array<const char*, 10> cursor;
};

struct Writer {
    Writer(const Tape& parent, const Counts& counts, Word bits, const std::filesystem::path& path)
        : file(path, parent.registers_end + 9 * 16 + parent.file.size - parent.suffix
                    + counts[0] + 4*(3*counts[1] + 2*counts[2] + counts[3] + counts[4] + counts[5])) {
        auto* data = file.data;
        std::memcpy(data, parent.file.data, parent.registers_end);
        std::memcpy(data + 24, &bits, 4);
        std::memcpy(data + 32, counts.data(), 72);
        data += parent.registers_end;
        auto lengths = column_sizes(counts);
        for (Size j = 1; j <= 9; ++j) {
            put(data, j);
            put(data, lengths[j]);
            cursor[j] = data;
            data += lengths[j];
            end[j] = data;
        }
        std::memcpy(data, parent.file.data + parent.suffix, parent.file.size - parent.suffix);
    }

    void append(Gate g) {
        *cursor[1]++ = char(g.op);
        if (g.arity() == 3) { put(cursor[2], g.a); put(cursor[3], g.b); put(cursor[4], g.target); }
        if (g.arity() == 2) { put(cursor[5], g.a); put(cursor[6], g.b); }
        if (g.arity() == 1) put(cursor[7], g.a);
        if (g.has_bit()) put(cursor[8], g.bit);
        if (g.conditional()) put(cursor[9], g.condition);
    }

    void finish() const {
        require(cursor == end, "actual output geometry differs from its counts");
        file.flush();
    }

    Mapping file;
    std::array<char*, 10> cursor{};
    std::array<char*, 10> end{};
};
}  // namespace kmb
