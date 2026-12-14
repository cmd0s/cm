/* Isolated arithmetic experiment. SPDX-License-Identifier: GPL-3.0-or-later */
#include <dlfcn.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <gmp.h>
#include "../../lib/omc-preinv.h"
#include <thread_support.h>

typedef void (*power_fn)(mpz_ptr, mpz_srcptr, mpz_srcptr, mpz_srcptr);
static power_fn powers[] = {mpz_powm, NULL, NULL};
static int backends = 2;

static void fail(const char *msg)
{
    fprintf(stderr, "%s\n", msg);
    exit(EXIT_FAILURE);
}

static void preinv(mpz_ptr out, mpz_srcptr a, mpz_srcptr e, mpz_srcptr d)
{
    if (!cm_try_preinv_powm(out, a, e, d))
        fail("unexpected fallback to GMP");
}

static void check_aliases_and_fallbacks(void)
{
    mpz_t a, e, d, expected, out;
    mpz_inits(a, e, d, expected, out, NULL);
    mpz_setbit(d, 1472);  /* 23 limbs, shift 63 */
    mpz_add_ui(d, d, 29);
    for (long sign = -1; sign <= 1; sign += 2) {
        for (long exp = 222; exp <= 223; ++exp) {
            mpz_set_si(a, -1);
            mpz_mul_2exp(a, a, 64);
            mpz_add_ui(a, a, 1);
            mpz_mul_si(a, a, sign);
            mpz_set_si(e, exp);
            mpz_powm(expected, a, e, d);
            mpz_set(out, a);
            preinv(out, out, e, d);
            if (mpz_cmp(out, expected))
                fail("base alias mismatch");
            mpz_set(out, e);
            preinv(out, a, out, d);
            if (mpz_cmp(out, expected))
                fail("exponent alias mismatch");
        }
    }

    mpz_set(out, d);
    if (cm_try_preinv_powm(out, a, e, out) || mpz_cmp(out, d))
        fail("modulus alias should fall back unchanged");
    mpz_set_ui(out, 17);
    mpz_set_ui(e, 0);
    if (cm_try_preinv_powm(out, a, e, d))
        fail("zero exponent should fall back");
    mpz_set_ui(e, 23);
    if (cm_try_preinv_powm(out, d, e, d))
        fail("multi-limb base should fall back");
    mpz_sub_ui(d, d, 1);
    if (cm_try_preinv_powm(out, a, e, d))
        fail("even modulus should fall back");
    mpz_set_ui(d, 13);
    if (cm_try_preinv_powm(out, a, e, d) || mpz_cmp_ui(out, 17))
        fail("unexpected result on fallback");
    mpz_clears(a, e, d, expected, out, NULL);
}

static double now(void)
{
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t))
        fail("clock_gettime failed");
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

/* Compute a complete base-2 strong probable prime test or the initial
   modular power in Tonelli-Shanks, with the exponent from lib/nt.c. */
static int trial(mpz_ptr raw, mpz_ptr last, power_fn power, long base, mpz_srcptr n)
{
    mpz_t a, e, nm1;
    mpz_inits(a, e, nm1, NULL);
    mpz_set_si(a, base);
    mpz_sub_ui(nm1, n, 1);
    const mp_bitcnt_t s = mpz_scan1(nm1, 0);
    mpz_tdiv_q_2exp(e, nm1, s);
    if (base != 2) {
        if (s == 1)
            mpz_add_ui(e, e, 1);
        else
            mpz_sub_ui(e, e, 1);
        mpz_tdiv_q_2exp(e, e, 1);
    }
    power(raw, a, e, n);
    mpz_set(last, raw);
    int ok = 0;
    if (base == 2) {
        ok = mpz_cmp_ui(last, 1) == 0 || mpz_cmp(last, nm1) == 0;
        for (mp_bitcnt_t i = 1; i < s && !ok; ++i) {
            mpz_powm_ui(last, last, 2, n);
            ok = mpz_cmp(last, nm1) == 0;
        }
    }
    mpz_clears(a, e, nm1, NULL);
    return ok;
}

static void compare(const char *kind, long base, mpz_srcptr n, int repeats)
{
    mpz_t raw[3], last[3];
    int ok[3];
    double seconds[3];
    const size_t bits = mpz_sizeinbase(n, 2);
    for (int j = 0; j < backends; ++j)
        mpz_inits(raw[j], last[j], NULL);
    /* One untimed warmup, then alternate forward and reverse order. */
    for (int rep = 0; rep <= repeats; ++rep) {
        for (int i = 0; i < backends; ++i) {
            int j = rep % 2 ? i : backends - i - 1;
            double start = now();
            ok[j] = trial(raw[j], last[j], powers[j], base, n);
            seconds[j] = now() - start;
        }
        for (int j = 1; j < backends; ++j)
            if (mpz_cmp(raw[0], raw[j]) || mpz_cmp(last[0], last[j]) || ok[0] != ok[j])
                fail("different modular residues or probable-prime decisions");
        if (rep) {
            printf("%s,%zu,%ld,%d,%.9f,%.9f", kind, bits, base, rep, seconds[0], seconds[1]);
            if (backends == 3)
                printf(",%.9f", seconds[2]);
            puts("");
        }
    }
    for (int j = 0; j < backends; ++j)
        mpz_clears(raw[j], last[j], NULL);
}

int main(int argc, char **argv)
{
    int check = argc > 1 && !strcmp(argv[1], "--check");
    argv += check;
    argc -= check;
    if (argc > 2)
        fail("usage: compare [--check] [path-to-local-gmp-6.3.0.dylib]");
    powers[1] = preinv;
    if (argc == 2) {
        /* macOS two-level namespaces keep FLINT on its original GMP. */
        void *lib = dlopen(argv[1], RTLD_LOCAL | RTLD_NOW | RTLD_FIRST);
        if (!lib) fail(dlerror());
        const char *const *v = dlsym(lib, "__gmp_version");
        powers[2] = (power_fn)dlsym(lib, "__gmpz_powm");
        if (!v || strcmp(*v, gmp_version) || !powers[2] || powers[2] == powers[0])
            fail("expected a separate GMP library of the same version");
        backends = 3;
    }
    flint_set_num_threads(1);
    fprintf(stderr, "GMP %s, FLINT %s, threads %d, optional GMP %s\n",
            gmp_version, flint_version, flint_get_num_threads(), argc == 2 ? argv[1] : "none");
    mpz_t n, t;
    mpz_inits(n, t, NULL);
    if (check) {
        check_aliases_and_fallbacks();
        for (int bits = 1536; bits <= 1600; ++bits) {
            mpz_set_ui(n, 1);
            mpz_mul_2exp(n, n, bits - 1);
            mpz_add_ui(n, n, 2 * bits + 3);
            compare("prp", 2, n, 0);
            compare("pos", 29, n, 0);
            compare("neg", -31, n, 0);
        }
        fprintf(stderr, "195 residue checks, alias and fallback checks passed\n");
    } else {
        printf("case,bits,base,rep,gmp_s,flint_powmod_s%s\n", backends == 3 ? ",local_gmp_s" : "");
        const int steps[] = {1000, 1300, 1500, 2000};
        const int offsets[] = {453, 11523, 2329, 4561};
        for (int i = 0; i < 4; ++i) {
            mpz_ui_pow_ui(n, 10, steps[i]);
            mpz_add_ui(n, n, offsets[i]);
            compare("prp_prime", 2, n, 4);
            for (int sign = 1; sign >= -1; sign -= 2) {
                long base = sign > 0 ? 281 : -283;
                mpz_set_ui(t, labs(base));
                while (mpz_si_kronecker(base, n) != 1 || !mpz_probab_prime_p(t, 0)) {
                    base += 4 * sign;
                    mpz_set_ui(t, labs(base));
                }
                compare("tonelli_power", base, n, 4);
            }
            /* An odd composite of the same bit length with nontrivial MR tail. */
            mpz_ui_pow_ui(n, 10, steps[i] / 2);
            mpz_add_ui(t, n, 11);
            mpz_add_ui(n, n, 3);
            mpz_mul(n, n, t);
            compare("prp_composite", 2, n, 4);
        }
    }
    mpz_clears(n, t, NULL);
    flint_cleanup();
    return 0;
}
