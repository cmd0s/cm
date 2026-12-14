/* Compare the complete cm_nt_next_prime domain against the former GMP loop.
   SPDX-License-Identifier: GPL-3.0-or-later

   From the root on macOS, with a configured .cm-lab/omc2 tree:
   mkdir -p .cm-lab/arith/sieve
   for mode in serial mpi; do
       flags=""
       if test "$mode" = mpi; then flags=-DWITH_MPI; fi
       clang -std=c99 -O3 -mcpu=native -ffunction-sections -Wl,-dead_strip \
         $flags -I.cm-lab/omc2 -I.cm-lab/prefix/include -I/opt/homebrew/include \
         -I/opt/homebrew/opt/open-mpi/include lab/test_sieve.c lib/nt.c \
         -L/opt/homebrew/lib -lgmp -o ".cm-lab/arith/sieve/$mode" || exit 1
       ".cm-lab/arith/sieve/$mode" || exit 1
   done
*/
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <sys/wait.h>
#include <time.h>
#include <unistd.h>
#include <gmp.h>

extern unsigned long cm_nt_next_prime(unsigned long n);

static double now(void)
{
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t))
        exit(1);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

static void check_range_error(unsigned long n)
{
    pid_t pid = fork();
    int status;
    if (pid == 0) {
        if (!freopen("/dev/null", "w", stdout))
            _exit(2);
        cm_nt_next_prime(n);
        _exit(0);
    }
    if (pid < 0 || waitpid(pid, &status, 0) != pid ||
        !WIFEXITED(status) || WEXITSTATUS(status) != 1) {
        fprintf(stderr, "expected exit 1 for n=%lu\n", n);
        exit(1);
    }
}

int main(void)
{
#ifdef WITH_MPI
    static unsigned long primes[664579];
    const unsigned long last = 9999991;
#else
    static unsigned long primes[9592];
    const unsigned long last = 99991;
#endif
    const size_t size = sizeof(primes) / sizeof(*primes);
    const double start = now();
    if (cm_nt_next_prime(0) != 2)
        return 1;
    const double sieve_seconds = now() - start;
    mpz_t p;
    double before = now();
    mpz_init_set_ui(p, 0);
    for (size_t i = 0; i < size; ++i) {
        mpz_nextprime(p, p);
        primes[i] = mpz_get_ui(p);
    }
    mpz_clear(p);
    const double gmp_seconds = now() - before;
    if (primes[size - 1] != last)
        return 1;
    unsigned long n = 0;
    for (size_t i = 0; i < size; ++i)
        for (; n < primes[i]; ++n)
            if (cm_nt_next_prime(n) != primes[i]) {
                fprintf(stderr, "incorrect next prime at %lu\n", n);
                return 1;
            }
    check_range_error(last);
    check_range_error(last + 1);
    check_range_error(ULONG_MAX);
    printf("%zu primes, %lu valid inputs, 3 boundaries OK, sieve %.6f s, GMP %.6f s\n",
           size, n, sieve_seconds, gmp_seconds);
    return 0;
}
