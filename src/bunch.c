#include "impl.h"

// (x', y') = (-y, x)
ATTR_HOT static inline void swap_neg(mpfr_ptr x, mpfr_ptr y) {
    assert(mpfr_get_prec(x) == mpfr_get_prec(y));
    mpfr_neg(y, y, MPFR_RNDN);
    mpfr_swap(x, y);
}

ATTR_HOT static void permute(mpfr_t *A, mpfr_t *Q, mpfr_ptr *g,
        unsigned long n, unsigned long i, unsigned long j)
{
    assert(i < j);
    assert(j < n);
    // Update A
    mpfr_swap(A[i*n+i], A[j*n+j]);
    mpfr_neg(A[i*n+j], A[i*n+j], MPFR_RNDN);
    for (unsigned long k = 0; k < i; k++) {
        swap_neg(A[k*n+i], A[k*n+j]);
    }
    for (unsigned long k = i+1; k < j; k++) {
        swap_neg(A[i*n+k], A[k*n+j]);
    }
    for (unsigned long k = j+1; k < n; k++) {
        swap_neg(A[i*n+k], A[j*n+k]);
    }
    // Update Q
    for (unsigned long k = 0; k < n; k++) {
        swap_neg(Q[i*n+k], Q[j*n+k]);
    }
    // Update g
    if (g != NULL) {
        swap_neg(g[i], g[j]);
    }
}

// e, u precision 2*p
ATTR_HOT static void pivot_1x1(mpfr_t *A, unsigned long n, unsigned long k,
        mpfr_ptr e, mpfr_ptr u) {
    assert(k < n);
    mpfr_srcptr pivot = A[k*n+k];
    assert(mpfr_get_prec(e) == mpfr_get_prec(u));
    assert(mpfr_get_prec(e) == 2 * mpfr_get_prec(pivot));
    assert(mpfr_regular_p(pivot));
    for (unsigned long i = k+1; i < n; i++) {
        if (UNLIKELY(mpfr_zero_p(A[k*n+i]))) {
            continue;
        }
        mpfr_div(e, A[k*n+i], pivot, MPFR_RNDN);
        for (unsigned long j = i; j < n; j++) {
            mpfr_mul(u, e, A[k*n+j], MPFR_RNDN);
            mpfr_sub(A[i*n+j], A[i*n+j], u, MPFR_RNDN);
        }
        mpfr_set(A[k*n+i], e, MPFR_RNDN);
    }
}

// s, p, u, v precision 2*p
ATTR_HOT static void pivot_2x2(mpfr_t *A, mpfr_t *Q, mpfr_ptr *g,
        unsigned long n, unsigned long k, mpfr_ptr s, mpfr_ptr p,
        mpfr_ptr u, mpfr_ptr v)
{
    const unsigned long k0 = k + 0;
    const unsigned long k1 = k + 1;
    assert(k1 < n);
    assert(mpfr_get_prec(s) == mpfr_get_prec(p));
    assert(mpfr_get_prec(u) == mpfr_get_prec(v));
    assert(mpfr_get_prec(s) == mpfr_get_prec(u));
    assert(mpfr_get_prec(s) == 2 * mpfr_get_prec(A[k0*n+k0]));
    assert(mpfr_regular_p(A[k0*n+k1]));
    mpfr_ptr t = u;
    eigen_2x2(A[k0*n+k0], A[k0*n+k1], A[k1*n+k1], s, p, t);
    // Update Q first before we clobber s & p
    for (unsigned long j = 0; j < n; j++) {
        rotate_2x2(Q[k0*n+j], Q[k1*n+j], s, p, u, v);
    }
    // Update g
    if (g != NULL) {
        rotate_2x2(g[k0], g[k1], s, p, u, v);
    }
    // Update A
    for (unsigned long i = 0; i < k0; i++) {
        rotate_2x2(A[i*n+k0], A[i*n+k1], s, p, u, v);
    }
    for (unsigned long j = k1 + 1; j < n; j++) {
        rotate_2x2(A[k0*n+j], A[k1*n+j], s, p, u, v);
    }
    mpfr_srcptr pivot_0 = A[k0*n+k0];
    mpfr_srcptr pivot_1 = A[k1*n+k1];
    assert(mpfr_regular_p(pivot_0));
    assert(mpfr_regular_p(pivot_1));
    mpfr_ptr e = s;
    mpfr_ptr f = p;
    for (unsigned long i = k1 + 1; i < n; i++) {
        if (UNLIKELY(mpfr_zero_p(A[k0*n+i]) && mpfr_zero_p(A[k1*n+i]))) {
            continue;
        }
        mpfr_div(e, A[k0*n+i], pivot_0, MPFR_RNDN);
        mpfr_div(f, A[k1*n+i], pivot_1, MPFR_RNDN);
        for (unsigned long j = i; j < n; j++) {
            mpfr_mul(u, e, A[k0*n+j], MPFR_RNDN);
            mpfr_mul(v, f, A[k1*n+j], MPFR_RNDN);
            mpfr_add(u, u, v, MPFR_RNDN);
            mpfr_sub(A[i*n+j], A[i*n+j], u, MPFR_RNDN);
        }
        mpfr_set(A[k0*n+i], e, MPFR_RNDN);
        mpfr_set(A[k1*n+i], f, MPFR_RNDN);
    }
}

ATTR_HOT static mpfr_srcptr maximum_off_diagonal(const mpfr_t *A, unsigned long n,
        unsigned long k, unsigned long *i1, unsigned long *j1)
{
    assert(k + 1 < n);
    unsigned long i0 = k;
    unsigned long j0 = k + 1;
    mpfr_srcptr max = A[i0*n+j0];
    assert(!mpfr_nan_p(max));
    for (unsigned long i = k; i < n; ++i) {
        for (unsigned long j = i+1; j < n; ++j) {
            assert(!mpfr_nan_p(A[i*n+j]));
            if (mpfr_cmpabs(A[i*n+j], max) > 0) {
                i0 = i;
                j0 = j;
                max = A[i0*n+j0];
            }
        }
    }
    *i1 = i0;
    *j1 = j0;
    return max;
}

ATTR_HOT static mpfr_srcptr maximum_diagonal(const mpfr_t *A, unsigned long n,
        unsigned long k, unsigned long *l1)
{
    assert(k < n);
    unsigned long l0 = k;
    mpfr_srcptr max = A[l0*n+l0];
    assert(!mpfr_nan_p(max));
    for (unsigned long l = k+1; l < n; ++l) {
        assert(!mpfr_nan_p(A[l*n+l]));
        if (mpfr_cmpabs(A[l*n+l], max) > 0) {
            l0 = l;
            max = A[l0*n+l0];
        }
    }
    *l1 = l0;
    return max;
}

void bunch(mpfr_t *A, mpfr_t *Q, mpfr_ptr *g, unsigned long n, tmp_ptr tmp) {
    if (UNLIKELY(n == 0)) return;
    mpfr_prec_t prec = mpfr_get_prec(*A);
    mpfr_ptr alpha = tmp_push(tmp, prec);
    mpfr_ptr w = tmp_push(tmp, prec);
    mpfr_ptr s = tmp_push(tmp, 2 * prec);
    mpfr_ptr p = tmp_push(tmp, 2 * prec);
    mpfr_ptr u = tmp_push(tmp, 2 * prec);
    mpfr_ptr v = tmp_push(tmp, 2 * prec);

    // alpha = (1 + sqrt(17)) / 8
    mpfr_sqrt_ui(alpha, 17u, MPFR_RNDN);
    mpfr_add_ui(alpha, alpha, 1u, MPFR_RNDN);
    mpfr_div_2ui(alpha, alpha, 3u, MPFR_RNDN);
    
    unsigned long k = 0;
    while (k + 1 < n) {
        unsigned long l;
        mpfr_srcptr max_diag = maximum_diagonal(A, n, k, &l);
        assert(k <= l);
        assert(l < n);

        unsigned long i, j;
        mpfr_srcptr max_off_diag = maximum_off_diagonal(A, n, k, &i, &j);
        assert(k <= i);
        assert(i < j);
        assert(j < n);

        if (UNLIKELY(mpfr_zero_p(max_off_diag))) {
            break;
        }

        mpfr_mul(w, alpha, max_off_diag, MPFR_RNDN);
        if (mpfr_cmpabs(max_diag, w) >= 0) {
            if (l > k) {
                permute(A, Q, g, n, k, l);
            }
            pivot_1x1(A, n, k, s, u);
            k += 1;
        } else {
            if (i > k) {
                permute(A, Q, g, n, k, i);
            }
            if (j > k+1) {
                permute(A, Q, g, n, k+1, j);
            }
            pivot_2x2(A, Q, g, n, k, s, p, u, v);
            k += 2;
        }
    }

    tmp_pop(tmp, v);
    tmp_pop(tmp, u);
    tmp_pop(tmp, p);
    tmp_pop(tmp, s);
    tmp_pop(tmp, w);
    tmp_pop(tmp, alpha);
}
