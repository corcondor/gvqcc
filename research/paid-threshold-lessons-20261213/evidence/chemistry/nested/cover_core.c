/* Integer-only reducer for the affine second factor. */
typedef unsigned long long U64;
typedef unsigned U32;
enum { WORDS = 39, DIRECTIONS = 24 };

static inline int leading(U64 value) {
    return 63 - __builtin_clzll(value);
}

void calculate(const U32 *pivot_bits, const U32 *pivot_labels,
               const U64 *pivots, const U64 *live, const U64 *handles,
               U32 *images, U64 *witnesses, int count_pivots,
               int count_live, int count_handles) {
    int location[WORDS * 64];
    U64 remainders[128][WORDS];
    U64 combinations[128][2];
    U32 labels[128];
    U64 product[WORDS];
    for (int handle = 0; handle < count_handles; ++handle) {
        const U64 *h = handles + handle * WORDS;
        U32 *image = images + handle * DIRECTIONS;
        U64 *witness = witnesses + handle * DIRECTIONS * 2;
        for (int i = 0; i < WORDS * 64; ++i) location[i] = -1;
        int insertion = 0;
        for (int k = 0; k < count_live; ++k) {
            for (int i = 0; i < WORDS; ++i) product[i] = h[i] & live[k * WORDS + i];
            U32 target = 0;
            for (int i = 0; i < count_pivots; ++i) {
                int bit = pivot_bits[i], w = bit / 64;
                if ((product[w] >> (bit % 64)) & 1) {
                    const U64 *p = pivots + i * WORDS;
                    for (int j = 0; j <= w; ++j) product[j] ^= p[j];
                    target ^= pivot_labels[i];
                }
            }
            U64 lo = k < 64 ? (1ULL << k) : 0;
            U64 hi = k >= 64 ? (1ULL << (k - 64)) : 0;
            int w = WORDS - 1, inserted = 0;
            while (w >= 0) {
                if (!product[w]) {
                    --w;
                    continue;
                }
                int bit = 64 * w + leading(product[w]);
                int slot = location[bit];
                if (slot < 0) {
                    location[bit] = insertion;
                    for (int j = 0; j < WORDS; ++j) remainders[insertion][j] = product[j];
                    combinations[insertion][0] = lo;
                    combinations[insertion][1] = hi;
                    labels[insertion] = target;
                    ++insertion;
                    inserted = 1;
                    break;
                }
                for (int j = 0; j <= w; ++j) product[j] ^= remainders[slot][j];
                lo ^= combinations[slot][0];
                hi ^= combinations[slot][1];
                target ^= labels[slot];
            }
            if (inserted || !target) continue;
            U32 value = target;
            while (value) {
                int bit = leading(value);
                if (!image[bit]) {
                    image[bit] = target;
                    witness[2 * bit] = lo;
                    witness[2 * bit + 1] = hi;
                    break;
                }
                value ^= image[bit];
            }
        }
    }
}

void support(const U64 *masked_live, const U64 *handles, unsigned char *matches,
             int count_live, int count_handles) {
    for (int handle = 0; handle < count_handles; ++handle) {
        const U64 *h = handles + handle * WORDS;
        matches[handle] = 0;
        for (int i = 0; i < count_live; ++i) {
            const U64 *v = masked_live + i * WORDS;
            U64 parity = 0;
            for (int j = 0; j < WORDS; ++j) parity ^= h[j] & v[j];
            if (__builtin_parityll(parity)) {
                matches[handle] = 1;
                break;
            }
        }
    }
}
