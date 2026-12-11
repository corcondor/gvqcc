// Exact flip/plus search for the repeated 6 x 6 x 9 residue product.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>

using Term = std::array<uint16_t, 3>;
using Tensor = std::vector<Term>;

std::array<uint16_t, 36> signature(const Tensor& tensor) {
    std::array<uint16_t, 36> result{};
    for (const auto& [a, b, c] : tensor) {
        for (unsigned i = 0; i < 6; ++i) {
            for (unsigned j = 0; j < 6; ++j) {
                if ((a >> i & 1) && (b >> j & 1)) result[6*i+j] ^= c;
            }
        }
    }
    return result;
}

bool zero(const Term& a) { return !a[0] || !a[1] || !a[2]; }

void clean(Tensor& tensor) {
    tensor.erase(std::remove_if(tensor.begin(), tensor.end(), zero), tensor.end());
}

bool reduce(Tensor& tensor) {
    for (unsigned i = 0; i < tensor.size(); ++i) {
        for (unsigned j = i + 1; j < tensor.size(); ++j) {
            auto& a = tensor[i];
            auto& b = tensor[j];
            const unsigned eq = (a[0] == b[0]) + (a[1] == b[1]) + (a[2] == b[2]);
            if (eq < 2) continue;
            for (unsigned k = 0; k < 3; ++k) if (a[k] != b[k]) a[k] ^= b[k];
            if (eq == 3) a[0] = 0;
            b[0] = 0;
            clean(tensor);
            return true;
        }
    }
    return false;
}

void flip(Term& a, Term& b, unsigned common, bool forward) {
    unsigned j = (common + (forward ? 1 : 2)) % 3;
    unsigned k = (common + (forward ? 2 : 1)) % 3;
    a[j] ^= b[j];
    b[k] ^= a[k];
}

void plus(Tensor& tensor, unsigned i, unsigned j, unsigned common, bool forward) {
    auto& a = tensor[i];
    auto& b = tensor[j];
    Term middle = a;
    middle[common] = b[common];
    a[common] ^= b[common];
    flip(middle, b, common, forward);
    tensor.push_back(middle);
    clean(tensor);
}

Tensor load(const char* path) {
    std::ifstream file(path);
    Tensor start;
    Term row;
    while (file >> row[0] >> row[1] >> row[2]) start.push_back(row);
    if (start.empty()) throw std::runtime_error("input tensor is empty");
    return start;
}

bool compress_slices(Tensor& tensor) {
    for (unsigned axis=0;axis<3;++axis) {
        unsigned i=(axis+1)%3, j=(axis+2)%3;
        for (unsigned a=0;a<tensor.size();++a) {
            std::vector<unsigned> group;
            for (unsigned b=a;b<tensor.size();++b)
                if (tensor[a][axis]==tensor[b][axis]) group.push_back(b);
            if (group.size()<3) continue;
            for (unsigned order=0;order<2;++order,std::swap(i,j)) {
                std::array<unsigned,9> basis{},coefficients{};
                std::vector<unsigned> keep;
                std::vector<unsigned> weights;
                for (unsigned at:group) {
                    unsigned mask=tensor[at][i], combination=0;
                    for (int bit=8;bit>=0;--bit) {
                        if (!(mask>>bit&1)) continue;
                        if (!basis[bit]) {
                            basis[bit]=mask;
                            coefficients[bit]=combination^(1u<<keep.size());
                            combination=1u<<keep.size();
                            keep.push_back(at);
                            weights.push_back(0);
                            break;
                        }
                        mask^=basis[bit];
                        combination^=coefficients[bit];
                    }
                    for (unsigned w=0;w<weights.size();++w)
                        if (combination>>w&1) weights[w]^=tensor[at][j];
                }
                if (keep.size()==group.size()) continue;
                for (unsigned w:group)
                    if (std::find(keep.begin(),keep.end(),w)==keep.end()) tensor[w][axis]=0;
                for (unsigned w=0;w<keep.size();++w) tensor[keep[w]][j]=weights[w];
                clean(tensor);
                return true;
            }
        }
    }
    return false;
}

int main(int argc, char** argv) {
    if (argc != 5 && argc != 6)
        throw std::runtime_error("usage: tensor_search IN OUT SEED SECONDS [second-seed]");
    const Tensor start=load(argv[1]);
    const auto expected = signature(start);
    const Tensor expanded=argc==6?load(argv[5]):start;
    if (signature(expanded)!=expected) throw std::runtime_error("second seed gives a different tensor");
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(std::stoi(argv[4]));
    std::mt19937 rng(std::stoul(argv[3]));
    auto tensor = start;
    auto best = start;
    std::vector<std::array<unsigned, 3>> flips;
    uint64_t attempted = 0;
    int cap = static_cast<int>(best.size()) + 2;
    while (std::chrono::steady_clock::now() < deadline) {
        ++attempted;
        while (reduce(tensor)) {}
        if (attempted%17==0) while (compress_slices(tensor)) {}
        if (tensor.size() < best.size()) {
            if (signature(tensor) != expected) throw std::runtime_error("search changed the tensor");
            best = tensor;
            std::ofstream out(argv[2]);
            for (const auto& t : best) out << t[0] << ' ' << t[1] << ' ' << t[2] << '\n';
            std::cout << "improved: " << best.size() << " at " << attempted << std::endl;
            return 0;
        }
        if (attempted % 3500 == 0) {
            tensor = (rng()%2 ? best : expanded);
            cap = std::max(static_cast<int>(tensor.size()), static_cast<int>(best.size()) + 1 + static_cast<int>(rng() % 6));
        }
        flips.clear();
        for (unsigned i = 0; i < tensor.size(); ++i) {
            for (unsigned j = i + 1; j < tensor.size(); ++j) {
                for (unsigned axis = 0; axis < 3; ++axis) {
                    if (tensor[i][axis] == tensor[j][axis]) flips.push_back({i,j,axis});
                }
            }
        }
        if (flips.empty() || (tensor.size() < static_cast<unsigned>(cap) && rng()%7 == 0)) {
            unsigned i = rng() % tensor.size();
            unsigned j = rng() % tensor.size();
            if (j != i) plus(tensor, i, j, rng()%3, rng()%2);
        } else {
            auto [i, j, axis] = flips[rng()%flips.size()];
            if (rng()%2) std::swap(i,j);
            flip(tensor[i], tensor[j], axis, rng()%2);
            clean(tensor);
        }
    }
    std::cout << "best " << best.size() << ", explored " << attempted << std::endl;
}
