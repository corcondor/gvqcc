// Adapter for the unmodified KickMix 1.0.0 256-lane simulator.
// Both the Python bindings and this adapter use the same two-stage seed sequence.
#include <array>
#include <cstdio>
#include <cstring>
#include <memory>
#include <random>

#include "kickmix/circuit/circuit.h"
#include "kickmix/sim/sim.h"
#include "kickmix/simd/simd.h"

// The borrowed Circuit pointers refer to vectors owned by Tape below.
kickmix::Circuit::~Circuit() = default;

namespace {
using kickmix::Circuit;
using Word = kickmix::b256;
constexpr size_t lanes = 256;
constexpr size_t bytes_per_word = lanes / 8;
static_assert(sizeof(Word) == bytes_per_word);

struct Tape {
    Circuit circuit;
    std::vector<kickmix::OpType> opcodes;
    std::array<std::vector<uint32_t>, 8> operands;
};

template <class T>
void read_exact(FILE *stream, T *target, size_t count) {
    if (count != 0 && std::fread(target, sizeof(T), count, stream) != count) {
        throw std::runtime_error("truncated KMB");
    }
}

std::array<uint64_t, 2> packet(FILE *stream) {
    std::array<uint64_t, 2> header{};
    read_exact(stream, header.data(), header.size());
    return header;
}

template <class T>
void read_column(FILE *stream, uint64_t kind, uint64_t length, std::vector<T> &values) {
    if (packet(stream) != std::array<uint64_t, 2>{kind, length * sizeof(T)}) {
        throw std::runtime_error("wrong KMB column geometry");
    }
    values.resize(length);
    read_exact(stream, values.data(), values.size());
}

std::mt19937_64 batch_rng(const uint32_t *seed) {
    std::seed_seq master_seed(seed, seed + 8);
    std::mt19937_64 master(master_seed);
    std::array<uint32_t, 8> chunk{};
    for (size_t i = 0; i < 4; ++i) {
        auto word = master();
        chunk[2 * i] = static_cast<uint32_t>(word);
        chunk[2 * i + 1] = static_cast<uint32_t>(word >> 32);
    }
    std::seed_seq chunk_seed(chunk.begin(), chunk.end());
    return std::mt19937_64(chunk_seed);
}

void write_words(std::span<Word> state, size_t length, const uint32_t *ids, const uint8_t *packed) {
    for (size_t i = 0; i < length; ++i) {
        std::array<uint64_t, 4> words{};
        std::memcpy(words.data(), packed + bytes_per_word * i, bytes_per_word);
        state[ids[i]] = Word::from_u64s(words);
    }
}

void read_word(uint8_t *destination, const Word &source) {
    std::array<uint64_t, 4> words{source.u64(0), source.u64(1), source.u64(2), source.u64(3)};
    std::memcpy(destination, words.data(), bytes_per_word);
}
}  // namespace

extern "C" __declspec(dllexport) Tape *open_kmb(const wchar_t *path, uint64_t qubits, uint64_t bits, uint64_t ops) {
    try {
        std::unique_ptr<FILE, int (*)(FILE *)> stream(_wfopen(path, L"rb"), std::fclose);
        if (!stream) {
            return nullptr;
        }
        const std::array<uint8_t, 16> expected_magic{0xd7,0x50,0xc7,0xd5,0xc3,0x29,0xd3,0x26,
            0xe3,0xcc,0x9f,0x68,0x34,0xf2,0xb8,0xbf};
        std::array<uint8_t, 16> magic{};
        std::array<uint32_t, 4> format{};
        std::array<uint64_t, 9> dimensions{};
        read_exact(stream.get(), magic.data(), magic.size());
        read_exact(stream.get(), format.data(), format.size());
        read_exact(stream.get(), dimensions.data(), dimensions.size());
        if (magic != expected_magic || format[0] != 2 || format[1] != qubits || format[2] != bits
                || dimensions[0] != ops || dimensions[6] || dimensions[7] || dimensions[8]) {
            throw std::runtime_error("unexpected DQI KMB header");
        }
        std::vector<char> register_payload;
        for (size_t i = 0; i < format[3]; ++i) {
            auto [kind, bytes] = packet(stream.get());
            if (kind != 0 || bytes < 8 || bytes > 1 << 20) {
                throw std::runtime_error("invalid KMB register packet");
            }
            register_payload.resize(bytes);
            read_exact(stream.get(), register_payload.data(), register_payload.size());
        }
        auto tape = std::make_unique<Tape>();
        read_column(stream.get(), 1, ops, tape->opcodes);
        std::array<uint64_t, 8> lengths{dimensions[1], dimensions[1], dimensions[1], dimensions[2],
            dimensions[2], dimensions[3], dimensions[4], dimensions[5]};
        for (size_t i = 0; i < lengths.size(); ++i) {
            read_column(stream.get(), i + 2, lengths[i], tape->operands[i]);
        }
        if (packet(stream.get()) != std::array<uint64_t, 2>{10, 0}) {
            throw std::runtime_error("benchmark DQI cannot contain rotation angles");
        }
        if (packet(stream.get()) != std::array<uint64_t, 2>{11, 8}) {
            throw std::runtime_error("invalid KMB informational packet");
        }
        uint64_t number_of_tags{};
        read_exact(stream.get(), &number_of_tags, 1);
        if (number_of_tags || std::fgetc(stream.get()) != EOF) {
            throw std::runtime_error("unexpected data after DQI tape");
        }
        Circuit &c = tape->circuit;
        c.num_ops = ops;
        c.num_qubits = qubits;
        c.num_bits = bits;
        c.op_types = tape->opcodes.data();
        c.qqq0 = tape->operands[0].data();
        c.qqq1 = tape->operands[1].data();
        c.qqq2 = tape->operands[2].data();
        c.qq0 = tape->operands[3].data();
        c.qq1 = tape->operands[4].data();
        c.q0 = tape->operands[5].data();
        c.b0 = tape->operands[6].data();
        c.bc = tape->operands[7].data();
        return tape.release();
    } catch (const std::exception &error) {
        std::fprintf(stderr, "%s\n", error.what());
        return nullptr;
    }
}

extern "C" __declspec(dllexport) void close_kmb(Tape *tape) {
    delete tape;
}

extern "C" __declspec(dllexport) int run_batch(
    const Tape *tape, const uint32_t *seed, size_t num_q_inputs, const uint32_t *q_ids, const uint8_t *q_inputs,
    size_t num_b_inputs, const uint32_t *b_ids, const uint8_t *b_inputs,
    uint8_t *q_outputs, uint8_t *b_outputs, uint8_t *phase, uint64_t *counts) {
    try {
        kickmix::Sim<Word, true> sim(batch_rng(seed));
        const Circuit &c = tape->circuit;
        sim.ensure_big_enough_state_for(c.num_qubits, c.num_bits);
        write_words(sim.qubit_span(), num_q_inputs, q_ids, q_inputs);
        write_words(sim.bit_span(), num_b_inputs, b_ids, b_inputs);
        sim.apply(c);
        for (size_t i = 0; i < c.num_qubits; ++i) {
            read_word(q_outputs + bytes_per_word * i, sim.qubit_span()[i]);
        }
        for (size_t i = 0; i < num_b_inputs; ++i) {
            read_word(b_outputs + bytes_per_word * i, sim.bit_span()[b_ids[i]]);
        }
        read_word(phase, sim.global_phase_ref());
        for (size_t op = 0; op < 256; ++op) {
            const auto &counter = sim.new_op_counters[op];
            counts[op] = 0;
            for (size_t lane = 0; lane < lanes; ++lane) {
                counts[op] += counter.compute_total(lane);
            }
        }
        return 0;
    } catch (const std::exception &error) {
        std::fprintf(stderr, "%s\n", error.what());
        return 1;
    }
}
