#include "impl.h"

void norm_inf_R_sub_I(mpfr_ptr norm, const mpfr_t *A, mpfr_ptr *y,
        unsigned long n, tmp_ptr tmp)
{
    mpfr_set_zero(norm, 0);
    if (UNLIKELY(n == 0)) return;
    assert(mpfr_get_prec(*y) >= mpfr_get_prec(*A));
    mpfr_ptr u = tmp_push(tmp, mpfr_get_prec(norm));
    int inex;
    for (unsigned long i = 0; i < n; i++) {
        for (unsigned long j = i+1; j < n; j++) {
            inex = mpfr_abs(y[j], A[i*n+j], MPFR_RNDU), assert(inex == 0);
        }
        mpfr_sum(u, y + (i+1), n - (i+1), MPFR_RNDU);
        if (mpfr_cmp(u, norm) > 0) {
            inex = mpfr_set(norm, u, MPFR_RNDU), assert(inex == 0);
        }
    }
    tmp_pop(tmp, u);
}

void norm_1_R_sub_I(mpfr_ptr norm, const mpfr_t *A, mpfr_ptr *y,
        unsigned long n, tmp_ptr tmp)
{
    mpfr_set_zero(norm, 0);
    if (UNLIKELY(n == 0)) return;
    assert(mpfr_get_prec(*y) >= mpfr_get_prec(*A));
    mpfr_ptr u = tmp_push(tmp, mpfr_get_prec(norm));
    int inex;
    for (unsigned long i = 0; i < n; i++) {
        for (unsigned long j = 0; j < i; j++) {
            inex = mpfr_abs(y[j], A[j*n+i], MPFR_RNDU), assert(inex == 0);
        }
        mpfr_sum(u, y, i, MPFR_RNDU);
        if (mpfr_cmp(u, norm) > 0) {
            inex = mpfr_set(norm, u, MPFR_RNDU), assert(inex == 0);
        }
    }
    tmp_pop(tmp, u);
}

void norm_2_R_sub_I(mpfr_ptr norm_2, const mpfr_t *A, mpfr_ptr *y,
        unsigned long n, tmp_ptr tmp)
{
    mpfr_ptr norm_1 = tmp_push(tmp, mpfr_get_prec(norm_2));
    mpfr_ptr norm_inf = norm_2;
    norm_1_R_sub_I(norm_1, A, y, n, tmp);
    norm_inf_R_sub_I(norm_inf, A, y, n, tmp);
    mpfr_mul(norm_2, norm_1, norm_inf, MPFR_RNDU);
    mpfr_sqrt(norm_2, norm_2, MPFR_RNDU);
    tmp_pop(tmp, norm_1);
}

void norm_inf_R_inv_sub_I(mpfr_ptr norm, const mpfr_t *A, mpfr_ptr *y,
        mpfr_ptr *z, unsigned long n)
{
    mpfr_set_zero(norm, 0);
    if (UNLIKELY(n == 0)) return;
    assert(mpfr_get_prec(*y) == mpfr_get_prec(*A));
    assert(mpfr_get_prec(*z) == 2 * mpfr_get_prec(*A));
    int inex;
    for (unsigned long i = n; i --> 0; ) {
        for (unsigned long j = i+1; j < n; j++) {
            inex = mpfr_mul(z[j], A[i*n+j], y[j], MPFR_RNDU), assert(inex == 0);
            inex = mpfr_abs(z[j], z[j], MPFR_RNDU), assert(inex == 0);
        }
        mpfr_sum(y[i], z + (i+1), n - (i+1), MPFR_RNDU);
        if (mpfr_cmp(y[i], norm) > 0) {
            inex = mpfr_set(norm, y[i], MPFR_RNDU), assert(inex == 0);
        }
        mpfr_add_ui(y[i], y[i], 1u, MPFR_RNDU);
    }
}

void norm_1_R_inv_sub_I(mpfr_ptr norm, const mpfr_t *A, mpfr_ptr *y,
        mpfr_ptr *z, unsigned long n)
{
    mpfr_set_zero(norm, 0);
    if (UNLIKELY(n == 0)) return;
    assert(mpfr_get_prec(*y) == mpfr_get_prec(*A));
    assert(mpfr_get_prec(*z) == 2 * mpfr_get_prec(*A));
    int inex;
    for (unsigned long i = 0; i < n; i++) {
        for (unsigned long j = 0; j < i; j++) {
            inex = mpfr_mul(z[j], A[j*n+i], y[j], MPFR_RNDU), assert(inex == 0);
            inex = mpfr_abs(z[j], z[j], MPFR_RNDU), assert(inex == 0);
        }
        mpfr_sum(y[i], z, i, MPFR_RNDU);
        if (mpfr_cmp(y[i], norm) > 0) {
            inex = mpfr_set(norm, y[i], MPFR_RNDU);
            assert(inex == 0);
        }
        mpfr_add_ui(y[i], y[i], 1u, MPFR_RNDU);
    }
}

void norm_2_R_inv_sub_I(mpfr_ptr norm_2, const mpfr_t *A, mpfr_ptr *y,
        mpfr_ptr *z, unsigned long n, tmp_ptr tmp)
{
    mpfr_ptr norm_1 = tmp_push(tmp, mpfr_get_prec(norm_2));
    mpfr_ptr norm_inf = norm_2;
    norm_1_R_inv_sub_I(norm_1, A, y, z, n);
    norm_inf_R_inv_sub_I(norm_inf, A, y, z, n);
    mpfr_mul(norm_2, norm_1, norm_inf, MPFR_RNDU);
    mpfr_sqrt(norm_2, norm_2, MPFR_RNDU);
    tmp_pop(tmp, norm_1);
}

void cond_inf_R_sub_1(mpfr_ptr cond, const mpfr_t *A, mpfr_ptr *y,
        mpfr_ptr *z, unsigned long n, tmp_ptr tmp)
{
    mpfr_ptr norm_R = tmp_push(tmp, mpfr_get_prec(cond));
    mpfr_ptr norm_R_inv = tmp_push(tmp, mpfr_get_prec(cond));
    mpfr_ptr u = cond;
    mpfr_ptr v = norm_R;
    norm_inf_R_sub_I(norm_R, A, y, n, tmp);
    norm_inf_R_inv_sub_I(norm_R_inv, A, y, z, n);
    mpfr_add(u, norm_R, norm_R_inv, MPFR_RNDU);
    mpfr_mul(v, norm_R, norm_R_inv, MPFR_RNDU);
    mpfr_add(cond, u, v, MPFR_RNDU);
    tmp_pop(tmp, norm_R_inv);
    tmp_pop(tmp, norm_R);
}

void cond_1_R_sub_1(mpfr_ptr cond, const mpfr_t *A, mpfr_ptr *y,
        mpfr_ptr *z, unsigned long n, tmp_ptr tmp)
{
    mpfr_ptr norm_R = tmp_push(tmp, mpfr_get_prec(cond));
    mpfr_ptr norm_R_inv = tmp_push(tmp, mpfr_get_prec(cond));
    mpfr_ptr u = cond;
    mpfr_ptr v = norm_R;
    norm_1_R_sub_I(norm_R, A, y, n, tmp);
    norm_1_R_inv_sub_I(norm_R_inv, A, y, z, n);
    mpfr_add(u, norm_R, norm_R_inv, MPFR_RNDU);
    mpfr_mul(v, norm_R, norm_R_inv, MPFR_RNDU);
    mpfr_add(cond, u, v, MPFR_RNDU);
    tmp_pop(tmp, norm_R_inv);
    tmp_pop(tmp, norm_R);
}

void cond_2_R_sub_1(mpfr_ptr cond, const mpfr_t *A, mpfr_ptr *y,
        mpfr_ptr *z, unsigned long n, tmp_ptr tmp)
{
    mpfr_ptr norm_R = tmp_push(tmp, mpfr_get_prec(cond));
    mpfr_ptr norm_R_inv = tmp_push(tmp, mpfr_get_prec(cond));
    mpfr_ptr u = cond;
    mpfr_ptr v = norm_R;
    norm_2_R_sub_I(norm_R, A, y, n, tmp);
    norm_2_R_inv_sub_I(norm_R_inv, A, y, z, n, tmp);
    mpfr_add(u, norm_R, norm_R_inv, MPFR_RNDU);
    mpfr_mul(v, norm_R, norm_R_inv, MPFR_RNDU);
    mpfr_add(cond, u, v, MPFR_RNDU);
    tmp_pop(tmp, norm_R_inv);
    tmp_pop(tmp, norm_R);
}

