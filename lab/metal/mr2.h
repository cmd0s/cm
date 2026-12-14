/* SPDX-License-Identifier: GPL-3.0-or-later
   Same arithmetic for the Metal kernel and its portable CPU cross-check.
   One candidate per thread. Base 2^16 makes a*b + t + carry fit in uint. */
#ifdef __METAL_VERSION__
#include <metal_stdlib>
using namespace metal;
#define LOCAL thread
#define INPUT device const
#else
#include <stdint.h>
typedef uint32_t uint;
typedef uint16_t ushort;
#define LOCAL
#define INPUT const
#endif

#define MASK16 65535u

/* Given x + high * R < 2*n, reduce once. R = 2^(16*w). */
static inline void reduce_once(LOCAL uint *x, uint high, LOCAL const uint *n, uint w)
{
    uint j = w;
    while (j && x[j-1] == n[j-1]) --j;
    if (!high && j && x[j-1] < n[j-1]) return;
    uint borrow = 0;
    for (j = 0; j < w; ++j) {
        uint z = x[j] - n[j] - borrow;
        x[j] = z & MASK16;
        borrow = z >> 31;
    }
}

static inline void twice_mod(LOCAL uint *x, LOCAL const uint *n, uint w)
{
    uint carry = 0;
    for (uint j = 0; j < w; ++j) {
        uint z = 2u * x[j] + carry;
        x[j] = z & MASK16;
        carry = z >> 16;
    }
    reduce_once(x, carry, n, w);
}

/* Coarsely integrated operand scanning, specialized to x*x/R modulo n. */
static inline void square_mont(LOCAL uint *x, LOCAL const uint *n, uint w, uint inv)
{
    uint t[MAX_LIMBS + 1] = {0};
    for (uint i = 0; i < w; ++i) {
        uint carry = 0;
        for (uint j = 0; j < w; ++j) {
            uint z = x[i] * x[j] + t[j] + carry;
            t[j] = z & MASK16;
            carry = z >> 16;
        }
        uint top = t[w] + carry;
        uint m = (t[0] * inv) & MASK16;
        carry = (t[0] + m * n[0]) >> 16;
        for (uint j = 1; j < w; ++j) {
            uint z = m * n[j] + t[j] + carry;
            t[j-1] = z & MASK16;
            carry = z >> 16;
        }
        top += carry;
        t[w-1] = top & MASK16;
        t[w] = top >> 16;
    }
    for (uint j = 0; j < w; ++j) x[j] = t[j];
    reduce_once(x, t[w], n, w);
}

static inline uint bit_at(LOCAL const uint *n, uint i)
{
    return (n[i / 16] >> (i % 16)) & 1u;
}

/* Precondition checked on the host: n >= 3, n odd, 1 <= w <= MAX_LIMBS. */
static inline uint strong_base2(INPUT ushort *src, uint w)
{
    uint n[MAX_LIMBS], one[MAX_LIMBS] = {0}, x[MAX_LIMBS];
    for (uint j = 0; j < w; ++j) n[j] = src[j];
    uint inv = 1;
    for (uint j = 0; j < 4; ++j) inv *= 2u - n[0] * inv;
    inv = (0u - inv) & MASK16;
    one[0] = 1;
    for (uint j = 0; j < 16*w; ++j) twice_mod(one, n, w);
    for (uint j = 0; j < w; ++j) x[j] = one[j];

    /* s = v2(n-1). The high bits of n give (n-1) >> s directly. */
    uint s = 1, bits = 16*w;
    while (!bit_at(n, s)) ++s;
    while (!bit_at(n, bits-1)) --bits;
    for (uint i = bits; i > s; --i) {
        square_mont(x, n, w, inv);
        if (bit_at(n, i-1)) twice_mod(x, n, w);
    }
    uint diff = 0, borrow = 0;
    for (uint j = 0; j < w; ++j) {
        diff |= x[j] ^ one[j];
        uint z = n[j] - one[j] - borrow;
        one[j] = z & MASK16;  /* now -1 in Montgomery form */
        borrow = z >> 31;
    }
    if (diff == 0) return 1;
    for (uint i = 0; i < s; ++i) {
        if (i) square_mont(x, n, w, inv);
        diff = 0;
        for (uint j = 0; j < w; ++j) diff |= x[j] ^ one[j];
        if (diff == 0) return 1;
    }
    return 0;
}

#ifdef __METAL_VERSION__
kernel void batch_mr2(device const ushort *input [[buffer(0)]],
                      device uint *out [[buffer(1)]],
                      uint idx [[thread_position_in_grid]])
{
    out[idx] = strong_base2(input + idx * MAX_LIMBS, MAX_LIMBS);
}
#endif
