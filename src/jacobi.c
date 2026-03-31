#include "impl.h"

ATTR_HOT static void jacobi_eliminate(mpfr_t *A, mpfr_t *Q, mpfr_ptr *g,
        unsigned long n, unsigned long i, unsigned long j,
        mpfr_ptr s, mpfr_ptr p, mpfr_ptr u, mpfr_ptr v)
{
    assert(i < j);
    assert(j < n);
    assert(mpfr_regular_p(A[i*n+j]));
    // Update A
    mpfr_ptr t = u;
    eigen_2x2(A[i*n+i], A[i*n+j], A[j*n+j], s, p, t);
    for (unsigned long k = 0; k < i; k++) {
        rotate_2x2(A[k*n+i], A[k*n+j], s, p, u, v);
    }
    for (unsigned long k = i+1; k < j; k++) {
        rotate_2x2(A[i*n+k], A[k*n+j], s, p, u, v);
    }
    for (unsigned long k = j+1; k < n; k++) {
        rotate_2x2(A[i*n+k], A[j*n+k], s, p, u, v);
    }
    // Update Q
    for (unsigned long k = 0; k < n; k++) {
        rotate_2x2(Q[i*n+k], Q[j*n+k], s, p, u, v);
    }
    // Update g
    if (g != NULL) {
        rotate_2x2(g[i], g[j], s, p, u, v);
    }
}

ATTR_HOT static mpfr_srcptr maximum_off_diagonal(const mpfr_t *A,
        unsigned long n, unsigned long *i1, unsigned long *j1)
{
    assert(n > 1);
    unsigned long i0 = 0;
    unsigned long j0 = 1;
    mpfr_srcptr max = A[i0*n+j0];
    assert(!mpfr_nan_p(max));
    for (unsigned long i = 0; i < n; i++) {
        for (unsigned long j = i+1; j < n; j++) {
            assert(!mpfr_nan_p(A[i*n+j]));
            if (mpfr_cmpabs(A[i*n+j], max) > 0) {
                i0 = i;
                j0 = j;
                max = A[i0*n+j0];
            }
        }
    }
    assert(i0 < j0);
    assert(j0 < n);
    *i1 = i0;
    *j1 = j0;
    return max;
}

ATTR_HOT static mpfr_srcptr maximum_in_col(const mpfr_t *A, unsigned long n,
        unsigned long k, unsigned long *i1, unsigned long *j1)
{
    assert(n > 1);
    assert(k < n);
    unsigned long i0 = 0;
    unsigned long j0 = k + (k == 0); // = k > 0 ? k : 1;
    mpfr_srcptr max = A[i0*n+j0];
    assert(!mpfr_nan_p(max));
    for (unsigned long i = 1; i < k; i++) {
        assert(!mpfr_nan_p(A[i*n+k]));
        if (mpfr_cmpabs(A[i*n+k], max) > 0) {
            i0 = i;
            j0 = k;
            max = A[i0*n+j0];
        }
    }
    // k+1 + (k == 0)  =  k > 0 ? k+1 : 2
    for (unsigned long j = k+1 + (k == 0); j < n; j++) {
        assert(!mpfr_nan_p(A[k*n+j]));
        if (mpfr_cmpabs(A[k*n+j], max) > 0) {
            i0 = k;
            j0 = j;
            max = A[i0*n+j0];
        }
    }
    assert(i0 < j0);
    assert(j0 < n);
    assert(i0 == k || j0 == k);
    *i1 = i0;
    *j1 = j0;
    return max;
}

void jacobi_sweep_cyclic(mpfr_t *A, mpfr_t *Q, mpfr_ptr *g, unsigned long n,
        tmp_ptr tmp)
{
    if (UNLIKELY(n == 0)) return;
    mpfr_prec_t prec = mpfr_get_prec(*A);
    mpfr_ptr s = tmp_push(tmp, 2 * prec);
    mpfr_ptr p = tmp_push(tmp, 2 * prec);
    mpfr_ptr u = tmp_push(tmp, 2 * prec);
    mpfr_ptr v = tmp_push(tmp, 2 * prec);
    for (unsigned long i = 0; i < n; i++) {
        for (unsigned long j = i + 1; j < n; j++) {
            if (UNLIKELY(mpfr_zero_p(A[i*n+j]))) {
                continue;
            }
            jacobi_eliminate(A, Q, g, n, i, j, s, p, u, v);
        }
    }
    tmp_pop(tmp, v);
    tmp_pop(tmp, u);
    tmp_pop(tmp, p);
    tmp_pop(tmp, s);
}

void jacobi_sweep_maximum(mpfr_t *A, mpfr_t *Q, mpfr_ptr *g, unsigned long n,
        tmp_ptr tmp)
{
    if (UNLIKELY(n == 0)) return;
    mpfr_prec_t prec = mpfr_get_prec(*A);
    mpfr_ptr s = tmp_push(tmp, 2 * prec);
    mpfr_ptr p = tmp_push(tmp, 2 * prec);
    mpfr_ptr u = tmp_push(tmp, 2 * prec);
    mpfr_ptr v = tmp_push(tmp, 2 * prec);
    unsigned long N = (n * (n - 1)) / 2;
    for (unsigned long l = 0; l < N; l++) {
        unsigned long i, j;
        mpfr_srcptr max_off_diag = maximum_off_diagonal(A, n, &i, &j);
        assert(i < j);
        assert(j < n);
        if (UNLIKELY(mpfr_zero_p(max_off_diag))) {
            break;
        }
        jacobi_eliminate(A, Q, g, n, i, j, s, p, u, v);
    }
    tmp_pop(tmp, v);
    tmp_pop(tmp, u);
    tmp_pop(tmp, p);
    tmp_pop(tmp, s);
}

void jacobi_sweep_balanced(mpfr_t *A, mpfr_t *Q, mpfr_ptr *g, unsigned long n,
        tmp_ptr tmp)
{
    if (UNLIKELY(n == 0)) return;
    mpfr_prec_t prec = mpfr_get_prec(*A);
    mpfr_ptr s = tmp_push(tmp, 2 * prec);
    mpfr_ptr p = tmp_push(tmp, 2 * prec);
    mpfr_ptr u = tmp_push(tmp, 2 * prec);
    mpfr_ptr v = tmp_push(tmp, 2 * prec);
    unsigned long N = n / 2; // = ceil((n - 1) / 2)
    for (unsigned long l = 0; l < N; l++) {
        bool all_zero = true;
        for (unsigned long k = 0; k < n; k++) {
            unsigned long i, j;
            mpfr_srcptr max_col = maximum_in_col(A, n, k, &i, &j);
            assert(i < j);
            assert(j < n);
            assert(i == k || j == k);
            if (UNLIKELY(mpfr_zero_p(max_col))) {
                continue;
            }
            all_zero = false;
            jacobi_eliminate(A, Q, g, n, i, j, s, p, u, v);
        }
        if (UNLIKELY(all_zero)) {
            break;
        }
    }
    tmp_pop(tmp, v);
    tmp_pop(tmp, u);
    tmp_pop(tmp, p);
    tmp_pop(tmp, s);
}
