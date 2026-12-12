// Improve a small width-three XAG by solving one masked AND truth table at a time.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>

using U = std::uint64_t;
constexpr int Words = 8;
using Truth = std::array<U, Words>;

Truth operator^(const Truth& x, const Truth& y) {
    Truth v{};
    for (int j = 0; j < Words; ++j) v[j] = x[j] ^ y[j];
    return v;
}

Truth operator&(const Truth& x, const Truth& y) {
    Truth v{};
    for (int j = 0; j < Words; ++j) v[j] = x[j] & y[j];
    return v;
}

int count(const Truth& x) {
    int c = 0;
    for (U v : x) c += std::popcount(v);
    return c;
}

void set(Truth& x, int i) { x[i / 64] |= U{1} << (i % 64); }

Truth lin(const std::vector<Truth>& x, unsigned mask) {
    Truth value{};
    while (mask) {
        value = value ^ x[std::countr_zero(mask)];
        mask &= mask - 1;
    }
    return value;
}

struct Gate { unsigned left, right; };
struct Circuit { std::vector<Gate> ands; unsigned output; };

struct Task {
    int n, cases;
    std::vector<int> groups;
    std::vector<Truth> input;
    Truth target{}, one{};

    explicit Task(std::istream& in) {
        int group_count;
        in >> n >> cases >> group_count;
        if (n < 1 || n > 12 || cases > Words * 64) throw std::runtime_error("invalid chart");
        groups.resize(group_count);
        for (int& g : groups) {
            in >> g;
            if (g < 1 || g > 4) throw std::runtime_error("invalid group");
        }
        input.resize(n);
        for (int i = 0; i < cases; ++i) {
            unsigned word, bit;
            in >> word >> bit;
            if (!in || bit > 1) throw std::runtime_error("invalid truth row");
            for (int j = 0; j < n; ++j) if (word >> j & 1) set(input[j], i);
            if (bit) set(target, i);
            set(one, i);
        }
    }

    Circuit initial(std::mt19937& rng) const {
        Circuit c{{},0};
        for (int size : groups) {
            for (int j = 0; j < size; ++j) {
                const unsigned mask = (1u << (n+j)) - 1;
                c.ands.push_back({static_cast<unsigned>(rng()) & mask, static_cast<unsigned>(rng()) & mask});
            }
        }
        return c;
    }

    Truth eval(const Circuit& c, int substitute = -1, bool value = false,
               std::vector<Truth>* factors = nullptr, std::vector<Truth>* output_basis = nullptr) const {
        std::vector<Truth> out{one};
        out.insert(out.end(), input.begin(), input.end());
        Truth sum{};
        int index = 0;
        for (int size : groups) {
            auto local = input;
            for (int j = 0; j < size; ++j, ++index) {
                const auto [a,b] = c.ands[index];
                Truth p = lin(local, a) & lin(local, b);
                if (index == substitute) {
                    if (factors) *factors = local;
                    p = value ? one : Truth{};
                }
                local.push_back(p);
                if (j < size-1) out.push_back(p);
                else sum = sum ^ p;
            }
        }
        if (output_basis) *output_basis = out;
        return sum ^ lin(out, c.output);
    }

    void optimize_output(Circuit& c) const {
        const unsigned before = c.output;
        c.output = 0;
        std::vector<Truth> out;
        const Truth root = eval(c, -1, false, nullptr, &out);
        const Truth residual = root ^ target;
        const int dim = static_cast<int>(out.size()) - 1;
        std::vector<int> coefficients(1u << dim);
        for (int i = 0; i < cases; ++i) {
            unsigned w = 0;
            for (int j = 0; j < dim; ++j)
                w |= ((out[j+1][i/64] >> (i%64)) & 1) << j;
            coefficients[w] += ((residual[i/64] >> (i%64)) & 1) ? -1 : 1;
        }
        for (unsigned len = 1; len < coefficients.size(); len *= 2)
            for (unsigned base = 0; base < coefficients.size(); base += 2*len)
                for (unsigned j = base; j < base+len; ++j) {
                    const int a = coefficients[j];
                    const int b = coefficients[j+len];
                    coefficients[j] = a+b;
                    coefficients[j+len] = a-b;
                }
        int best = -1;
        for (unsigned j = 0; j < coefficients.size(); ++j) {
            if (std::abs(coefficients[j]) > best) {
                best = std::abs(coefficients[j]);
                c.output = (j << 1) | (coefficients[j] < 0);
            }
        }
        if (best < cases-2*count(residual ^ lin(out, before))) throw std::logic_error("invalid Walsh result");
    }

    int optimize_gate(Circuit& c, int at, std::mt19937& rng) const {
        std::vector<Truth> forms;
        const Truth low = eval(c, at, false, &forms);
        const Truth change = low ^ eval(c, at, true);
        const Truth residual = low ^ target;
        const int outside = count(residual & (one ^ change));
        const unsigned limit = 1u << forms.size();
        std::vector<Truth> maybe(limit);
        for (unsigned m = 1; m < limit; ++m)
            maybe[m] = maybe[m & (m-1)] ^ forms[std::countr_zero(m)];

        Gate best = c.ands[at];
        int wrong = count((residual & change) ^ (maybe[best.left] & maybe[best.right] & change));
        if (!wrong) return outside;
        std::vector<unsigned> left{best.left,best.right,best.left ^ best.right};
        for (unsigned j = 0; j < forms.size(); ++j) left.push_back(1u << j);
        for (int j = 0; j < 28; ++j) left.push_back(rng() % limit);
        for (unsigned a : left) {
            const Truth care = maybe[a] & change;
            const int miss = count(residual & (change ^ care));
            if (miss >= wrong) continue;
            const Truth want = residual & care;
            for (unsigned b = 0; b < limit; ++b) {
                const int error = miss + count(want ^ (maybe[b] & care));
                if (error < wrong) {
                    best = {a,b};
                    wrong = error;
                }
            }
        }
        c.ands[at] = best;
        return outside + wrong;
    }
};

int main(int argc, char** argv) {
    if (argc != 4) throw std::runtime_error("chart seed iterations");
    std::ifstream in(argv[1]);
    const Task task(in);
    std::mt19937 rng(std::stoul(argv[2]));
    const int iterations = std::stoi(argv[3]);
    Circuit c = task.initial(rng), best = c;
    int best_score = task.cases + 1;
    int stale = 0;
    for (int i = 0; i < iterations; ++i) {
        if (stale == 50) {
            c = (i % 5 == 0) ? task.initial(rng) : best;
            for (unsigned m = 0; m < 3; ++m) {
                const unsigned at = rng() % c.ands.size();
                const auto rnd = task.initial(rng);
                c.ands[at] = rnd.ands[at];
            }
            stale = 0;
        }
        if (i % 7 == 0) task.optimize_output(c);
        const int at = rng() % c.ands.size();
        const int score = task.optimize_gate(c, at, rng);
        if (score != count(task.eval(c) ^ task.target)) throw std::logic_error("inconsistent score");
        if (score < best_score) {
            best_score = score;
            best = c;
            stale = 0;
            std::cout << i << " wrong " << score << " out " << best.output;
            for (auto [a,b] : best.ands) std::cout << ' ' << a << ':' << b;
            std::cout << std::endl;
            if (!score) break;
        } else {
            ++stale;
        }
    }
}
