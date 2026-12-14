/* Optional small-base modular powering. SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef CM_OMC_PREINV_H
#define CM_OMC_PREINV_H

#include <flint/mpn_extras.h>

/* Added after FLINT 3.6. Source revision and checksum in lab/arith/build.sh. */
void flint_mpn_powmod_preinvn(mp_ptr, mp_srcptr, mp_srcptr, mp_size_t,
                              mp_size_t, mp_srcptr, mp_srcptr, ulong);

/* Return 0 without touching out to request the usual CM backend. */
static int cm_try_preinv_powm(mpz_ptr out, mpz_srcptr a, mpz_srcptr e, mpz_srcptr d)
{
    const mp_size_t n = mpz_size(d);
    if (out == d || mpz_sgn(d) <= 0 || !mpz_odd_p(d) || mpz_sgn(e) <= 0 ||
        n <= 22 || mpz_size(a) != 1)
        return 0;

    /* Operate on |a|, keeping the small-base path even for negative a.
       Save the sign first because out may alias a or e. */
    const int negate = mpz_sgn(a) < 0 && mpz_odd_p(e);
    mp_ptr m = flint_calloc(4 * n, sizeof(mp_limb_t));
    mp_ptr inv = m + n, base = inv + n, r = base + n;
    mpn_copyi(m, mpz_limbs_read(d), n);
    base[0] = mpz_getlimbn(a, 0);
    const ulong shift = flint_clz(m[n - 1]);
    if (shift) {
        mpn_lshift(m, m, n, shift);
        mpn_lshift(base, base, n, shift);
    }
    flint_mpn_preinvn(inv, m, n);
    flint_mpn_powmod_preinvn(r, base, mpz_limbs_read(e), mpz_size(e), n, m, inv, shift);
    if (mpn_cmp(r, m, n) >= 0 || (shift && mpn_rshift(r, r, n, shift))) {
        flint_free(m);
        return 0;
    }
    mpz_import(out, n, -1, sizeof(*r), 0, 0, r);
    if (negate && mpz_sgn(out))
        mpz_sub(out, d, out);
    flint_free(m);
    return 1;
}

#endif
