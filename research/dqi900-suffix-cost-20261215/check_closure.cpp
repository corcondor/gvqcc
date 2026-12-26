// Six variable Boolean functions. Constants are quotiented out by f <- f+f(0).
// Enumerate every hyperplane containing the inputs and the required subspace.
// C++17 with GCC/Clang. Do not disable assertions.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>

using Word = std::uint64_t;
using Rows = std::vector<Word>;

struct Basis {
    std::array<Word,64> row{}, tag{};
    // Carry a second word through the same row operations.
    // When the residue vanishes this gives one relation.
    bool insert(Word x, Word& y) {
        while (x) {
            int j = __builtin_ctzll(x);
            if (!row[j]) {
                row[j] = x;
                tag[j] = y;
                return true;
            }
            x ^= row[j];
            y ^= tag[j];
        }
        return false;
    }
    bool add(Word x) { Word z = 0; return insert(x,z); }
    Word reduce(Word x) const {
        Word z = 0;
        while (x) {
            int i = __builtin_ctzll(x);
            if (row[i]) x ^= row[i];
            else { z |= Word(1)<<i; x &= x-1; }
        }
        return z;
    }
};

int deficit(const Basis& plane, Rows live, const Rows& wanted) {
    Basis made;
    for (Word f : live) assert(made.add(f) && !plane.reduce(f));
    while (live.size()<21) {
        // For fixed a compute a basis of ker(b -> ab mod plane).
        // Break and start over as soon as one new product is generated.
        const int n = int(live.size());
        Word a = 0;
        for (unsigned j=1; j<(1u<<n) && int(live.size())==n; ++j) {
            a ^= live[__builtin_ctz(j)];
            Basis image;
            for (int i=0; i<n; ++i) {
                Word b = live[i];
                if (image.insert(plane.reduce(a&b),b)) continue;
                const Word product = a&b;
                assert(!plane.reduce(product));
                if (made.add(product)) {
                    live.push_back(product);
                    break;
                }
            }
        }
        if (int(live.size())==n) break;
    }
    int missing = 0;
    for (Word f : wanted) missing += made.add(f);
    return missing;
}

void verify(const Rows& products, const Rows& target, int expected) {
    Rows input;
    for (unsigned j=0; j<6; ++j) {
        Word a=0;
        for (unsigned i=0; i<64; ++i) if ((i>>j)&1) a |= Word(1)<<i;
        input.push_back(a);
    }
    Rows all = input;
    all.insert(all.end(),products.begin(),products.end());
    Basis space, needed;
    assert(all.size()==22);
    for (Word f : all) assert(!(f&1) && space.add(f));
    for (Word f : target) assert(!space.reduce(f) && needed.add(f));
    for (Word f : input) assert(!needed.reduce(f));
    int best=64, count=0;
    for (unsigned t=1; t<(1u<<16); ++t) {
        unsigned p=__builtin_ctz(t);
        Basis plane;
        for (Word f : input) assert(plane.add(f));
        for (unsigned i=0; i<16; ++i) if (i!=p)
            assert(plane.add(products[i] ^ ((t>>i)&1 ? products[p] : 0)));
        if (std::any_of(target.begin(),target.end(),[&](Word f){return plane.reduce(f)!=0;})) continue;
        ++count;
        best=std::min(best,deficit(plane,input,target));
    }
    assert(count==(1<<(22-target.size()))-1 && best==expected);
    std::printf("rank %zu   hyperplanes %d   min missing %d\n",target.size(),count,best);
}

int main() {
#ifdef NDEBUG
#error Assertions required
#endif
    verify(
        {0x8888888888888888ULL, 0xf000f000f000f000ULL, 0x33cc000033cc0000ULL,
         0x40b70700b048080ULL, 0x5500aa005500aa00ULL, 0x699669960000ULL,
         0x4488112244881122ULL, 0x3030303c0c0c0c0ULL, 0x11a014010a11004ULL,
         0x5a028140a051482ULL, 0x200b3c4a490e0c52ULL, 0xd140000020b1131cULL,
         0x1c0403734010094ULL, 0xd11084b5029a4170ULL, 0x62823080f1575840ULL,
         0x30190041c4468544ULL},
        {0xaaaaaaaaaaaaaaaaULL, 0x6666666666666666ULL, 0x3c3c3c3c3c3c3c3cULL,
         0xff00ff00ff00ff0ULL, 0xffff0000ffff00ULL, 0xffffffff0000ULL,
         0x776c956bf8fc7b6ULL, 0x1390c1e5685f056ULL, 0x4dd7d2fd45e22eULL,
         0x8bc599aa19938ULL, 0x26ae23eddf862faULL, 0x11bd07c8e5a92d4aULL,
         0x23403c9cf9d80cULL, 0x10ea5a9cca726aULL},
        2);
    verify(
        {0x8888888888888888ULL, 0xf000f000f000f000ULL, 0x33cc000033cc0000ULL,
         0x40b70700b048080ULL, 0x5500aa005500aa00ULL, 0x699669960000ULL,
         0x4488112244881122ULL, 0x3030303c0c0c0c0ULL, 0x11a014010a11004ULL,
         0x5a028140a051482ULL, 0x200b3c4a490e0c52ULL, 0xd140000020b1131cULL,
         0x1c0403734010094ULL, 0xd11084b5029a4170ULL, 0x62823080f1575840ULL,
         0x30190041c4468544ULL},
        {0xaaaaaaaaaaaaaaaaULL, 0x6666666666666666ULL, 0x3c3c3c3c3c3c3c3cULL,
         0xff00ff00ff00ff0ULL, 0xffff0000ffff00ULL, 0xffffffff0000ULL,
         0x26a1dc1220762faULL, 0x7e41c7dcd29a870ULL, 0x17fda50228421a4ULL,
         0x6e97ee61bc3a22ULL, 0x3423aec1aaae4ULL, 0x182764154a1ef31cULL,
         0x2bfc6506584134ULL, 0x167d874dfa45f6ULL, 0xeaaffb0eaa772ULL},
        2);
    verify(
        {0x8888888888888888ULL, 0xf000f000f000f000ULL, 0x611180006111800ULL,
         0x161016110801080ULL, 0x110e001e0010110ULL, 0xc00c033030030cc0ULL,
         0xfc0030330ULL, 0x489100402198002ULL, 0x80a0060020844824ULL,
         0x4160004800841406ULL, 0x8000ca6002204110ULL, 0xfffffffffffffffeULL,
         0x8480038050240024ULL, 0xc00004a20202c110ULL, 0x3517020004a00198ULL,
         0x14190009406a8a8ULL},
        {0xaaaaaaaaaaaaaaaaULL, 0x6666666666666666ULL, 0x3c3c3c3c3c3c3c3cULL,
         0xff00ff00ff00ff0ULL, 0xffff0000ffff00ULL, 0xffffffff0000ULL,
         0xfffffffeULL, 0x239f470c97515b0ULL, 0x197278540622eb6ULL,
         0x458b3d975064b8ULL, 0x6b2560d5c4536ULL, 0x7e2f2fa6144329aULL,
         0x102c7e33e6f1ed18ULL},
        3);
}
