#include "impl.h"

// y = Q x
// y != x
// z temp vector with double prec
void Q_dot(mpfr_ptr *y, const mpfr_t *Q, const mpfr_ptr *x, mpfr_ptr *z,
        unsigned long n)
{
    if (UNLIKELY(n == 0)) return;
    assert(y != x);
    assert(mpfr_get_prec(*y) == mpfr_get_prec(*x));
    assert(mpfr_get_prec(*Q) == mpfr_get_prec(*x));
    assert(mpfr_get_prec(*z) == 2 * mpfr_get_prec(*x));
    int inex;
    for (unsigned long i = 0; i < n; i++) {
        for (unsigned long j = 0; j < n; j++) {
            inex = mpfr_mul(z[j], Q[i*n+j], x[j], MPFR_RNDN);
            assert(inex == 0);
        }
        mpfr_sum(y[i], z, n, MPFR_RNDN);
    }
}

// y = Q^T x
// y != x
// z temp vector with double prec
void Q_T_dot(mpfr_ptr *y, const mpfr_t *Q, const mpfr_ptr *x, mpfr_ptr *z,
        unsigned long n)
{
    if (UNLIKELY(n == 0)) return;
    assert(y != x);
    assert(mpfr_get_prec(*y) == mpfr_get_prec(*x));
    assert(mpfr_get_prec(*Q) == mpfr_get_prec(*x));
    assert(mpfr_get_prec(*z) == 2 * mpfr_get_prec(*x));
    int inex;
    for (unsigned long i = 0; i < n; i++) {
        for (unsigned long j = 0; j < n; j++) {
            inex = mpfr_mul(z[j], Q[j*n+i], x[j], MPFR_RNDN);
            assert(inex == 0);
        }
        mpfr_sum(y[i], z, n, MPFR_RNDN);
    }
}

// y = D x
// y == x Ok
void D_dot(mpfr_ptr *y, const mpfr_t *A, const mpfr_ptr *x, unsigned long n) {
    if (UNLIKELY(n == 0)) return;
    assert(mpfr_get_prec(*y) == mpfr_get_prec(*x));
    assert(mpfr_get_prec(*A) == mpfr_get_prec(*x));
    for (unsigned long k = 0; k < n; k++) {
        mpfr_mul(y[k], A[k*n+k], x[k], MPFR_RNDN);
    }
}

// y = D^(-1) x
// y == x Ok
void D_inv_dot(mpfr_ptr *y, const mpfr_t *A, const mpfr_ptr *x, unsigned long n) {
    if (UNLIKELY(n == 0)) return;
    assert(mpfr_get_prec(*y) == mpfr_get_prec(*x));
    assert(mpfr_get_prec(*A) == mpfr_get_prec(*x));
    for (unsigned long k = 0; k < n; k++) {
        mpfr_div(y[k], x[k], A[k*n+k], MPFR_RNDN);
    }
}

// y = R x
// y == x Ok
// z temp vector with double prec
void R_dot(mpfr_ptr *y, const mpfr_t *A, const mpfr_ptr *x, mpfr_ptr *z,
        unsigned long n)
{
    if (UNLIKELY(n == 0)) return;
    assert(mpfr_get_prec(*y) == mpfr_get_prec(*x));
    assert(mpfr_get_prec(*A) == mpfr_get_prec(*x));
    assert(mpfr_get_prec(*z) == 2 * mpfr_get_prec(*x));
    int inex;
    for (unsigned long i = 0; i < n; i++) {
        inex = mpfr_set(z[i], x[i], MPFR_RNDN);
        assert(inex == 0);
        for (unsigned long j = i + 1; j < n; j++) {
            inex = mpfr_mul(z[j], A[i*n+j], x[j], MPFR_RNDN);
            assert(inex == 0);
        }
        mpfr_sum(y[i], z + i, n - i, MPFR_RNDN);
    }
}

// y = R^T x
// y == x Ok
// z temp vector with double prec
void R_T_dot(mpfr_ptr *y, const mpfr_t *A, const mpfr_ptr *x, mpfr_ptr *z,
        unsigned long n)
{
    if (UNLIKELY(n == 0)) return;
    assert(mpfr_get_prec(*y) == mpfr_get_prec(*x));
    assert(mpfr_get_prec(*A) == mpfr_get_prec(*x));
    assert(mpfr_get_prec(*z) == 2 * mpfr_get_prec(*x));
    int inex;
    for (unsigned long i = n; i --> 0; ) {
        inex = mpfr_set(z[i], x[i], MPFR_RNDN);
        assert(inex == 0);
        for (unsigned long j = i; j --> 0; ) {
            inex = mpfr_mul(z[j], A[j*n+i], x[j], MPFR_RNDN);
            assert(inex == 0);
        }
        mpfr_sum(y[i], z, i + 1, MPFR_RNDN);
    }
}

// y = R^(-1) x
// y == x Ok
// z temp vector with double prec
// Backwards Substitution
void R_inv_dot(mpfr_ptr *y, const mpfr_t *A, const mpfr_ptr *x, mpfr_ptr *z,
        unsigned long n)
{
    if (UNLIKELY(n == 0)) return;
    assert(mpfr_get_prec(*y) == mpfr_get_prec(*x));
    assert(mpfr_get_prec(*A) == mpfr_get_prec(*x));
    assert(mpfr_get_prec(*z) == 2 * mpfr_get_prec(*x));
    int inex;
    for (unsigned long i = n; i --> 0; ) {
        inex = mpfr_set(z[i], x[i], MPFR_RNDN);
        assert(inex == 0);
        for (unsigned long j = n; j --> i + 1; ) {
            inex = mpfr_mul(z[j], A[i*n+j], y[j], MPFR_RNDN);
            assert(inex == 0);
            inex = mpfr_neg(z[j], z[j], MPFR_RNDN);
            assert(inex == 0);
        }
        mpfr_sum(y[i], z + i, n - i, MPFR_RNDN);
    }
}

// y = R^(-T) x
// y == x Ok
// z temp vector with double prec
// Forwards Substitution
void R_T_inv_dot(mpfr_ptr *y, const mpfr_t *A, const mpfr_ptr *x, mpfr_ptr *z,
        unsigned long n)
{
    if (UNLIKELY(n == 0)) return;
    assert(mpfr_get_prec(*y) == mpfr_get_prec(*x));
    assert(mpfr_get_prec(*A) == mpfr_get_prec(*x));
    assert(mpfr_get_prec(*z) == 2 * mpfr_get_prec(*x));
    int inex;
    for (unsigned long i = 0; i < n; i++) {
        inex = mpfr_set(z[i], x[i], MPFR_RNDN);
        assert(inex == 0);
        for (unsigned long j = 0; j < i; j++) {
            inex = mpfr_mul(z[j], A[j*n+i], y[j], MPFR_RNDN);
            assert(inex == 0);
            inex = mpfr_neg(z[j], z[j], MPFR_RNDN);
            assert(inex == 0);
        }
        mpfr_sum(y[i], z, i + 1, MPFR_RNDN);
    }
}

// Multiply y = A x
// with A = Q^T R^T D R Q
void apply(mpfr_ptr *y, const mpfr_t *A, const mpfr_t *Q, mpfr_ptr *x,
        mpfr_ptr *z, unsigned long n)
{
    if (UNLIKELY(n == 0)) return;
    assert(y != x);
    assert(mpfr_get_prec(*y) == mpfr_get_prec(*x));
    assert(mpfr_get_prec(*A) == mpfr_get_prec(*x));
    assert(mpfr_get_prec(*Q) == mpfr_get_prec(*x));
    assert(mpfr_get_prec(*z) == 2 * mpfr_get_prec(*x));

    Q_dot(y, Q, x, z, n);
    R_dot(y, A, y, z, n);
    D_dot(x, A, y, n);
    R_T_dot(x, A, x, z, n);
    Q_T_dot(y, Q, x, z, n);
}

// Solve A y = x
// with A = Q^T R^T D R Q
// so A^(-1) = Q^T R^(-1) D^(-1) R^(-T) Q
void solve(mpfr_ptr *y, const mpfr_t *A, const mpfr_t *Q, mpfr_ptr *x,
        mpfr_ptr *z, unsigned long n)
{
    if (UNLIKELY(n == 0)) return;
    assert(y != x);
    assert(mpfr_get_prec(*y) == mpfr_get_prec(*x));
    assert(mpfr_get_prec(*A) == mpfr_get_prec(*x));
    assert(mpfr_get_prec(*Q) == mpfr_get_prec(*x));
    assert(mpfr_get_prec(*z) == 2 * mpfr_get_prec(*x));

    Q_T_inv_dot(y, Q, x, z, n);
    R_T_inv_dot(y, A, y, z, n);
    D_inv_dot(x, A, y, n);
    R_inv_dot(x, A, x, z, n);
    Q_inv_dot(y, Q, x, z, n);
}
