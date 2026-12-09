// SPDX-License-Identifier: Apache-2.0
#define main complete_main
#include "complete.cpp"
#undef main

Word boundary(const Poly &q, const Poly &projected, int degree, Word initial, Word point) {
    Poly n(degree);
    for (int i = 0; i < degree; ++i) n[i] = coefficient(q,projected,i);
    for (int i = degree; i < 68; ++i)
        if (coefficient(q,projected,i)) throw std::logic_error("invalid approximant row");
    return gf.mul(initial,evaluate(q,point)) ^ gf.mul(gf.mul(point,point),evaluate(n,point));
}

int main(int argc, char **argv) try {
    if (argc < 5 || argc > 7) throw std::runtime_error("usage: chart RAW.bin CASES.bin ANCHOR_A ANCHOR_B [DUAL.bin [ANCHOR.bin]]");
    const int a = std::stoi(argv[3]), b = std::stoi(argv[4]);
    if (a < 0 || a >= order || b < 0 || b >= order || a == b)
        throw std::runtime_error("invalid anchor indexes");
    std::ifstream src(argv[1],std::ios::binary);
    std::ofstream dest(argv[2],std::ios::binary);
    if (!src || !dest) throw std::runtime_error("input or output unavailable");
    std::ofstream dual;
    if (argc >= 6) {
        dual.open(argv[5],std::ios::binary);
        if (!dual) throw std::runtime_error("dual output unavailable");
    }
    std::ofstream anchors;
    if (argc == 7) {
        anchors.open(argv[6],std::ios::binary);
        if (!anchors) throw std::runtime_error("anchor output unavailable");
    }
    const Word u = gf.exp[a], v = gf.exp[b], uv = gf.mul(u,v), sum = u^v;
    const Word rc = gf.inv(u), sc = gf.inv(v);
    Poly raw(70), projected(68);
    int total = 0, top = 0, unrepresented_top = 0, included = 0;
    std::array<int,4> modes{};
    while (src.read(reinterpret_cast<char*>(raw.data()), 70*sizeof(Word))) {
        ++total;
        for (int j = 0; j < 68; ++j)
            projected[j] = raw[j+2] ^ gf.mul(sum,raw[j+1]) ^ gf.mul(uv,raw[j]);
        const Poly actual = berlekamp_massey(raw).q;
        const auto bm = berlekamp_massey(projected);
        top += actual.size() == 36;
        if (bm.degree != 34) {
            unrepresented_top += actual.size() == 36;
            if (argc >= 6 && bm.degree == 35 && actual.size() == 36) {
                Poly small(bm.lag);
                small.insert(small.end(),bm.backup.begin(),bm.backup.end());
                if (small.size() > 35 || bm.q.size() > 36 || small[1] > 1)
                    throw std::logic_error("unexpected dual basis layout");
                const Word linear = raw[1] ^ gf.mul(sum,raw[0]);
                const Word da = raw[0] ^ gf.mul(linear,rc), db = raw[0] ^ gf.mul(linear,sc);
                std::array<Word,110> item{};
                std::copy(small.begin()+2,small.end(),item.begin());
                std::copy(bm.q.begin()+1,bm.q.end(),item.begin()+33);
                item[68] = boundary(small,projected,34,da,rc);
                item[69] = boundary(small,projected,34,db,sc);
                item[70] = boundary(bm.q,projected,35,da,rc);
                item[71] = boundary(bm.q,projected,35,db,sc);
                if (!(item[68] && item[69])) throw std::logic_error("singular dual chart");
                item[72] = small[1];
                std::copy(actual.begin()+1,actual.end(),item.begin()+73);
                const auto shot = static_cast<unsigned>(total-1);
                item[108] = static_cast<Word>(shot);
                item[109] = static_cast<Word>(shot >> 16);
                dual.write(reinterpret_cast<const char*>(item.data()),item.size()*sizeof(Word));
            }
            if (argc == 7 && bm.degree == 33 && actual.size() == 36 && bm.q.size() == 34) {
                std::array<Word,70> item{};
                std::copy(bm.q.begin()+1,bm.q.end(),item.begin());
                std::copy(actual.begin()+1,actual.end(),item.begin()+33);
                const auto shot = static_cast<unsigned>(total-1);
                item[68] = static_cast<Word>(shot);
                item[69] = static_cast<Word>(shot >> 16);
                anchors.write(reinterpret_cast<const char*>(item.data()),item.size()*sizeof(Word));
            }
            continue;
        }
        if (bm.lag < 2 || bm.q.size() > 35 || bm.backup.size()+bm.lag > 36)
            throw std::logic_error("incorrect fixed-degree support chart");
        Poly second(bm.lag);
        second.insert(second.end(),bm.backup.begin(),bm.backup.end());
        const Word linear = raw[1] ^ gf.mul(sum,raw[0]);
        const Word da = raw[0] ^ gf.mul(linear,rc), db = raw[0] ^ gf.mul(linear,sc);
        std::array<Word,112> item{};
        std::copy(bm.q.begin()+1,bm.q.end(),item.begin());
        std::copy(second.begin()+2,second.end(),item.begin()+34);
        item[68] = boundary(bm.q,projected,34,da,rc);
        item[69] = boundary(bm.q,projected,34,db,sc);
        item[70] = boundary(second,projected,35,da,rc);
        item[71] = boundary(second,projected,35,db,sc);
        std::copy(actual.begin(),actual.end(),item.begin()+72);
        item[108] = Word((item[68]!=0) + 2*(item[69]!=0));
        item[109] = static_cast<Word>(actual.size()-1);
        const auto shot = static_cast<unsigned>(total-1);
        item[110] = static_cast<Word>(shot);
        item[111] = static_cast<Word>(shot >> 16);
        ++modes[item[108]];
        dest.write(reinterpret_cast<const char *>(item.data()),item.size()*sizeof(Word));
        ++included;
    }
    if (!src.eof() || src.gcount() || !dest || (argc >= 6 && !dual) || (argc == 7 && !anchors))
        throw std::runtime_error("incomplete records");
    std::cout << "{\"shots\":" << total << ",\"rank35\":" << top
              << ",\"rank35_outside_rank34_chart\":" << unrepresented_top
              << ",\"charted\":" << included << ",\"boundary_cases\":[" << modes[0] << ','
              << modes[1] << ',' << modes[2] << ',' << modes[3] << "]}\n";
    return 0;
} catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
}
