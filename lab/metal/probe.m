/* SPDX-License-Identifier: GPL-3.0-or-later */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <gmp.h>
#ifdef USE_METAL
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#endif

#define MAX_LIMBS 64
#include "mr2.h"

static void fail(const char *msg)
{
    fprintf(stderr, "%s\n", msg);
    exit(1);
}

static uint number(const char *s, uint lo, uint hi)
{
    char *end;
    unsigned long v = strtoul(s, &end, 10);
    if (*end || v < lo || v > hi) fail("Invalid integer or value outside supported range.");
    return (uint)v;
}

static double now(void)
{
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t)) fail("clock_gettime failed");
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

/* Deliberately compare the same strong base-2 predicate, including 2047. */
static uint gmp_mr2(mpz_srcptr n)
{
    mpz_t minus, d, x;
    mpz_inits(minus, d, x, NULL);
    mpz_sub_ui(minus, n, 1);
    mp_bitcnt_t s = mpz_scan1(minus, 0);
    mpz_fdiv_q_2exp(d, minus, s);
    mpz_set_ui(x, 2);
    mpz_powm(x, x, d, n);
    uint pass = mpz_cmp_ui(x, 1) == 0 || mpz_cmp(x, minus) == 0;
    for (mp_bitcnt_t i = 1; !pass && i < s; ++i) {
        mpz_mul(x, x, x);
        mpz_mod(x, x, n);
        pass = mpz_cmp(x, minus) == 0;
    }
    mpz_clears(minus, d, x, NULL);
    return pass;
}

static void pack(ushort *dst, mpz_t *ns, uint count, uint w)
{
    memset(dst, 0, count*w*sizeof(ushort));
    for (uint i = 0; i < count; ++i)
        mpz_export(dst + i*w, NULL, -1, sizeof(ushort), 0, 0, ns[i]);
}

#ifdef USE_METAL
static id<MTLDevice> gpu;
static id<MTLCommandQueue> queue;
static NSString *source;

static id<MTLComputePipelineState> compile_kernel(uint w)
{
    NSError *error = nil;
    NSString *code = [NSString stringWithFormat:@"#define MAX_LIMBS %u\n%@", w, source];
    id<MTLLibrary> lib = [gpu newLibraryWithSource:code options:nil error:&error];
    if (!lib) fail(error.localizedDescription.UTF8String);
    id<MTLFunction> kernel = [lib newFunctionWithName:@"batch_mr2"];
    if (!kernel) fail("Missing Metal kernel.");
    id<MTLComputePipelineState> pipeline =
        [gpu newComputePipelineStateWithFunction:kernel error:&error];
    if (!pipeline) fail(error.localizedDescription.UTF8String);
    return pipeline;
}

static void run_gpu(id<MTLComputePipelineState> pipeline, mpz_t *ns,
                    uint count, uint w, uint *out)
{
    @autoreleasepool {
        id<MTLBuffer> input = [gpu newBufferWithLength:count*w*sizeof(ushort)
                                               options:MTLResourceStorageModeShared];
        id<MTLBuffer> result = [gpu newBufferWithLength:count*sizeof(uint)
                                                options:MTLResourceStorageModeShared];
        if (!input || !result) fail("Metal allocation failed.");
        pack(input.contents, ns, count, w);
        memset(result.contents, 0xff, count*sizeof(uint));
        id<MTLCommandBuffer> cb = [queue commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
        if (!enc) fail("Metal command encoder unavailable.");
        [enc setComputePipelineState:pipeline];
        [enc setBuffer:input offset:0 atIndex:0];
        [enc setBuffer:result offset:0 atIndex:1];
        [enc dispatchThreads:MTLSizeMake(count, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(pipeline.threadExecutionWidth, 1, 1)];
        [enc endEncoding];
        [cb commit];
        [cb waitUntilCompleted];
        if (cb.status != MTLCommandBufferStatusCompleted)
            fail(cb.error.localizedDescription.UTF8String ?: "Metal command failed.");
        memcpy(out, result.contents, count*sizeof(uint));
    }
}
#endif

static void compare(const char *backend, mpz_t *ns, uint i, uint got, uint want)
{
    if (got != want) {
        gmp_fprintf(stderr, "%s mismatch at %u: n=%Zd got=%u expected=%u\n",
                    backend, i, ns[i], got, want);
        exit(1);
    }
}

static void test(uint bits, uint count, uint repeats, char **args)
{
    uint w = (bits + 15) / 16;
    if ((uint64_t)bits * count * w * w > 134217728u)
        fail("Batch too large for this prototype. Reduce count.");
    mpz_t *ns = calloc(count, sizeof(mpz_t));
    ushort *input = calloc(count*w, sizeof(ushort));
    uint *ref = calloc(count, sizeof(uint));
    if (!ns || !input || !ref) fail("Allocation failed.");
    gmp_randstate_t rng;
    gmp_randinit_mt(rng);
    gmp_randseed_ui(rng, 20261214);
    for (uint i = 0; i < count; ++i) {
        mpz_init(ns[i]);
        if (args) {
            if (mpz_set_str(ns[i], args[i], 10) || mpz_cmp_ui(ns[i], 3) < 0 ||
                mpz_even_p(ns[i]) || mpz_sizeinbase(ns[i], 2) > bits)
                fail("Expected odd decimal integers from 3 through 2^1024 - 1.");
        } else if (!repeats && bits == 16) {
            mpz_set_ui(ns[i], 3 + 2*i);
        } else if (!repeats && i < 8) {
            /* Sparse exponents, partial limbs and carries up to R-1. */
            mpz_setbit(ns[i], bits - i/2 - (i % 2));
            if (i % 2) mpz_add_ui(ns[i], ns[i], 1);
            else mpz_sub_ui(ns[i], ns[i], 1);
        } else {
            do {
                mpz_urandomb(ns[i], rng, bits);
                mpz_setbit(ns[i], bits - 1);
                mpz_setbit(ns[i], 0);
                if (i % 16 == 0) mpz_nextprime(ns[i], ns[i]);
            } while (mpz_sizeinbase(ns[i], 2) > bits);
        }
    }
    gmp_randclear(rng);
    pack(input, ns, count, w);
    uint passed = 0;
    for (uint i = 0; i < count; ++i) {
        ref[i] = gmp_mr2(ns[i]);
        passed += ref[i];
        compare("C", ns, i, strong_base2(input + i*w, w), ref[i]);
    }
#ifdef USE_METAL
    id<MTLComputePipelineState> pipeline = compile_kernel(w);
    uint *out = calloc(count, sizeof(uint));
    if (!out) fail("Allocation failed.");
    run_gpu(pipeline, ns, count, w, out);
    for (uint i = 0; i < count; ++i) compare("Metal", ns, i, out[i], ref[i]);
    double metal_time = 0;
#endif
    double cpu_time = 0;
    for (uint r = 0; r < repeats; ++r) {
        double start = now();
        for (uint i = 0; i < count; ++i) ref[i] = gmp_mr2(ns[i]);
        cpu_time += now() - start;
#ifdef USE_METAL
        start = now();
        run_gpu(pipeline, ns, count, w, out);
        metal_time += now() - start;
        for (uint i = 0; i < count; ++i) compare("Metal", ns, i, out[i], ref[i]);
#endif
    }
    printf("width_bits=%u count=%u base2_pass=%u C=OK", bits, count, passed);
    if (repeats) printf(" repeats=%u GMP_per_s=%.1f", repeats, count*repeats / cpu_time);
#ifdef USE_METAL
    printf(" Metal=OK");
    if (repeats) printf(" Metal_per_s=%.1f ratio=%.3f", count*repeats / metal_time,
                        cpu_time / metal_time);
    free(out);
#else
    printf(" Metal=SKIP");
#endif
    puts("");
    for (uint i = 0; i < count; ++i) {
        if (args) gmp_printf("%Zd %u\n", ns[i], ref[i]);
        mpz_clear(ns[i]);
    }
    free(ref);
    free(input);
    free(ns);
}

int main(int argc, char **argv)
{
    if (argc < 2) fail("Use run.sh.");
#ifdef USE_METAL
    @autoreleasepool {
        gpu = MTLCreateSystemDefaultDevice();
        if (!gpu) {
            fprintf(stderr, "No Metal device. Use run.sh --cpu-only for the C check.\n");
            return 77;
        }
        queue = [gpu newCommandQueue];
        if (!queue) fail("Metal queue unavailable.");
        source = [NSString stringWithContentsOfFile:[NSString stringWithUTF8String:argv[1]]
                                          encoding:NSUTF8StringEncoding error:NULL];
        if (!source) fail("Cannot load mr2.h.");
        printf("Metal device: %s\n", gpu.name.UTF8String);
#endif
        printf("GMP %s\n", gmp_version);
        if (argc == 2 || (argc == 3 && !strcmp(argv[2], "check"))) {
            test(16, 32767, 0, NULL);
            for (uint bits = 32; bits <= 512; bits *= 2) test(bits, 73, 0, NULL);
            test(1024, 31, 0, NULL);
        } else if (argc == 3 && !strcmp(argv[2], "series")) {
            test(128, 11, 7, NULL);
            test(128, 512, 7, NULL);
            test(128, 4096, 7, NULL);
            test(256, 2048, 7, NULL);
            test(512, 256, 7, NULL);
            test(1024, 32, 3, NULL);
        } else if (argc == 6 && !strcmp(argv[2], "bench")) {
            test(number(argv[3], 16, 1024), number(argv[4], 1, 8192),
                 number(argv[5], 1, 7), NULL);
        } else if (argc >= 4 && !strcmp(argv[2], "numbers")) {
            test(1024, (uint)argc-3, 0, argv+3);
        } else fail("Usage: run.sh [--cpu-only] [check | series | bench BITS COUNT REPEATS | numbers N ...]");
#ifdef USE_METAL
    }
#endif
    return 0;
}
