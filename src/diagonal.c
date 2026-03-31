#include "impl.h"

static mpfr_srcptr min(mpfr_ptr *d, unsigned long n) {
    assert(n > 0);
    mpfr_srcptr x = d[0];
    for (unsigned long i = 1; i < n; i++) {
        if (mpfr_cmp(d[i], x) < 0) {
            x = d[i];
        }
    }
    return x;
}

static mpfr_srcptr max(mpfr_ptr *d, unsigned long n) {
    assert(n > 0);
    mpfr_srcptr x = d[0];
    for (unsigned long i = 1; i < n; i++) {
        if (mpfr_cmp(d[i], x) > 0) {
            x = d[i];
        }
    }
    return x;
}

static void norm_gn(mpfr_ptr norm, mpfr_ptr *d, mpfr_ptr *g, mpfr_ptr *z,
        unsigned long n, mpfr_srcptr theta)
{
    unsigned long k = 0;
    for (unsigned long i = 0; i < n; i++) {
        int cmp = mpfr_cmp(d[i], theta);
        assert(cmp >= 0);
        if (cmp == 0) {
            int inex;
            inex = mpfr_sqr(z[k++], g[i], MPFR_RNDN), assert(inex == 0);
        }
    }
    assert(k > 0);
    mpfr_sum(norm, z, k, MPFR_RNDN);
    mpfr_sqrt(norm, norm, MPFR_RNDN);
}

static void norm_s_interior(mpfr_ptr norm, mpfr_ptr *d, mpfr_ptr *g, mpfr_ptr *z,
        unsigned long n)
{
    for (unsigned long i = 0; i < n; i++) {
        assert(mpfr_get_prec(g[i]) == mpfr_get_prec(d[i]));
        assert(mpfr_get_prec(norm) == mpfr_get_prec(z[i]));
        assert(mpfr_get_prec(norm) == 2 * mpfr_get_prec(d[i]));

        assert(mpfr_sgn(d[i]) > 0);
        mpfr_div(norm, g[i], d[i], MPFR_RNDN);
        mpfr_sqr(z[i], norm, MPFR_RNDN);
    }
    mpfr_sum(norm, z, n, MPFR_RNDN);
    mpfr_sqrt(norm, norm, MPFR_RNDN);
}

static unsigned long norm_s_hard(mpfr_ptr norm, mpfr_ptr *d, mpfr_ptr *g,
        mpfr_ptr *z, unsigned long n)
{
    unsigned long k = 0;
    for (unsigned long i = 0; i < n; i++) {
        assert(mpfr_get_prec(g[i]) == mpfr_get_prec(d[i]));
        assert(mpfr_get_prec(norm) == mpfr_get_prec(z[i]));
        assert(mpfr_get_prec(norm) == 2 * mpfr_get_prec(d[i]));

        int sgn = mpfr_sgn(d[i]);
        assert(sgn >= 0);
        if (sgn > 0) {
            mpfr_div(norm, g[i], d[i], MPFR_RNDN);
            mpfr_sqr(z[k++], norm, MPFR_RNDN);
        }
    }
    assert(k < n);
    mpfr_sum(norm, z, k, MPFR_RNDN);
    mpfr_sqrt(norm, norm, MPFR_RNDN);
    return k;
}

static void shift_d(mpfr_ptr *d, unsigned long n, mpfr_srcptr theta) {
    // theta is an element of d, so we need to take care to
    // update that last. Otherwise we would overwrite theta.
    unsigned long found_theta = 0;
    mpfr_ptr theta_mut;
    for (unsigned long i = 0; i < n; i++) {
        if (LIKELY(d[i] != theta)) {
            mpfr_sub(d[i], d[i], theta, MPFR_RNDN);
        } else {
            theta_mut = d[i];
            found_theta++;
        }
    }
    assert(found_theta == 1);
    mpfr_set_zero(theta_mut, 0);
}

static void unshift_d(mpfr_ptr *d, unsigned long n, mpfr_srcptr theta) {
    for (unsigned long i = 0; i < n; i++) {
        mpfr_add(d[i], d[i], theta, MPFR_RNDN);
    }
}

static void solve_interior(mpfr_ptr *s, mpfr_ptr *d, mpfr_ptr *g,
        unsigned long n)
{
    for (unsigned long i = 0; i < n; i++) {
        assert(mpfr_sgn(d[i]) > 0);
        mpfr_div(s[i], g[i], d[i], MPFR_RNDN);
        mpfr_neg(s[i], s[i], MPFR_RNDN);
    }
}

static void solve_hard(mpfr_ptr *s, mpfr_ptr *d, mpfr_ptr *g, mpfr_ptr *z,
        unsigned long n, unsigned long k, mpfr_srcptr radius, mpfr_ptr norm)
{
    assert(k < n);
    bool found_zero = false;
    for (unsigned long i = 0; i < n; i++) {
        assert(mpfr_sgn(d[i]) >= 0);
        if (mpfr_zero_p(d[i])) {
            if (!found_zero) {
                // z already stores the non-zero s_i in 0<=j<k
                int inex;
                inex = mpfr_sqr(z[k], radius, MPFR_RNDN), assert(inex == 0);
                mpfr_neg(z[k], z[k], MPFR_RNDN);
                mpfr_sum(norm, z, k+1, MPFR_RNDN);
                mpfr_neg(norm, norm, MPFR_RNDN);
                if (UNLIKELY(mpfr_sgn(norm) < 0)) {
                    // The calculation of the s_i in z are not exact and
                    // thus we may get a negative result due to that rounding.
                    mpfr_set_zero(norm, 0);
                }
                mpfr_sqrt(s[i], norm, MPFR_RNDN);
                found_zero = true;
            } else {
                mpfr_set_zero(s[i], 0);
            }
        } else {
            assert(mpfr_sgn(d[i]) > 0);
            mpfr_div(s[i], g[i], d[i], MPFR_RNDN);
            mpfr_neg(s[i], s[i], MPFR_RNDN);
        }
    }
    assert(found_zero);
}

static void solve_easy(mpfr_ptr *s, mpfr_ptr *g, unsigned long n,
        mpfr_srcptr lambda)
{
    assert(mpfr_sgn(lambda) > 0);
    for (unsigned long i = 0; i < n; i++) {
        mpfr_div(s[i], g[i], lambda, MPFR_RNDN);
        mpfr_neg(s[i], s[i], MPFR_RNDN);
    }
}

static void solve_general(mpfr_ptr *s, mpfr_ptr *d, mpfr_ptr *g, unsigned long n,
        mpfr_srcptr lambda, mpfr_ptr norm)
{
    assert(mpfr_sgn(lambda) >= 0);
    for (unsigned long i = 0; i < n; i++) {
        assert(mpfr_sgn(d[i]) >= 0);
        if (UNLIKELY(mpfr_zero_p(lambda) && mpfr_zero_p(d[i]))) {
            mpfr_set_zero(s[i], 0);
        } else {
            mpfr_add(norm, d[i], lambda, MPFR_RNDN);
            mpfr_div(s[i], g[i], norm, MPFR_RNDN);
            mpfr_neg(s[i], s[i], MPFR_RNDN);
        }
    }
}

static unsigned long secular(mpfr_ptr *d, mpfr_ptr *g, mpfr_ptr *z,
        unsigned long n, mpfr_srcptr radius, unsigned long maxiter,
        mpfr_ptr lambda, mpfr_ptr norm, tmp_ptr tmp)
{
    assert(n > 0);
    mpfr_prec_t prec = mpfr_get_prec(*d);
    assert(mpfr_get_prec(*g) == prec);
    assert(mpfr_get_prec(*z) == 2 * prec);
    assert(mpfr_get_prec(lambda) == 2 * prec);
    assert(mpfr_get_prec(norm) == 2 * prec);
    assert(mpfr_regular_p(radius));
    assert(mpfr_sgn(radius) > 0);
    assert(mpfr_number_p(lambda));
    assert(mpfr_sgn(lambda) >= 0);
    assert(mpfr_zero_p(min(d, n)));
    assert(mpfr_sgn(max(d, n)) > 0);

    MPFR_DECL_INIT(tol, 1);
    mpfr_set_ui_2exp(tol, 1u, -prec - prec / 2, MPFR_RNDN);

    mpfr_ptr err = tmp_push(tmp, 2 * prec);
    mpfr_ptr norm_scaled = tmp_push(tmp, 2 * prec);

    unsigned long iter;
    for (iter = 0; iter < maxiter; iter++) {
        assert(mpfr_sgn(lambda) >= 0);

        unsigned long k = 0;
        for (unsigned long i = 0; i < n; i++) {
            assert(mpfr_sgn(d[i]) >= 0);
            if (LIKELY(!mpfr_zero_p(lambda) || !mpfr_zero_p(d[i]))) {
                mpfr_add(norm, d[i], lambda, MPFR_RNDN);
                mpfr_div(norm, g[i], norm, MPFR_RNDN);
                mpfr_sqr(z[k], norm, MPFR_RNDN);
                k++;
            }
        }
        assert(k > 0);
        mpfr_sum(norm, z, k, MPFR_RNDN);
        mpfr_sqrt(err, norm, MPFR_RNDN);
        mpfr_sub(err, err, radius, MPFR_RNDN);
        mpfr_div(err, err, radius, MPFR_RNDN);

        //mpfr_printf("iter: %2ld,  lambda: %Re,  err: %Re\n", iter, lambda, err);
        if (mpfr_cmpabs(err, tol) <= 0) {
            break;
        }

        unsigned long l = 0;
        for (unsigned long i = 0; i < n; i++) {
            assert(mpfr_sgn(d[i]) >= 0);
            if (LIKELY(!mpfr_zero_p(lambda) || !mpfr_zero_p(d[i]))) {
                mpfr_add(norm_scaled, d[i], lambda, MPFR_RNDN);
                mpfr_div(z[l], z[l], norm_scaled, MPFR_RNDN);
                l++;
            }
        }
        assert(l == k);
        mpfr_sum(norm_scaled, z, l, MPFR_RNDN);
        mpfr_div(norm, norm, norm_scaled, MPFR_RNDN);
        mpfr_mul(err, err, norm, MPFR_RNDN);
        mpfr_add(lambda, lambda, err, MPFR_RNDN);
    }
    assert(iter < maxiter);

    tmp_pop(tmp, norm_scaled);
    tmp_pop(tmp, err);

    return iter;
}


// Solution is stored in s
// s may alias d or g.
unsigned long diagonal_problem(mpfr_ptr *s, mpfr_ptr *d, mpfr_ptr *g, mpfr_ptr *z,
        unsigned long n, mpfr_srcptr radius, unsigned long maxiter,
        tmp_ptr tmp)
{
    if (UNLIKELY(n == 0)) return 0;
    mpfr_prec_t prec = mpfr_get_prec(*d);
    assert(mpfr_get_prec(*g) == prec);
    assert(mpfr_get_prec(*z) == 2 * prec);
    assert(mpfr_regular_p(radius));
    assert(mpfr_sgn(radius) > 0);

    mpfr_ptr lambda = tmp_push(tmp, 2 * prec);
    mpfr_ptr norm = tmp_push(tmp, 2 * prec);

    mpfr_srcptr theta = min(d, n);
    norm_gn(norm, d, g, z, n, theta);
    mpfr_div(lambda, norm, radius, MPFR_RNDN);
    if (mpfr_cmp(theta, lambda) > 0) {
        mpfr_set(lambda, theta, MPFR_RNDN);
    }

    mpfr_ptr theta_copy = tmp_push(tmp, prec);
    mpfr_set(theta_copy, theta, MPFR_RNDN);

    bool solved = false;
    unsigned long iter = 0;
    if (mpfr_sgn(theta) > 0) {
        //printf("SPD\n");
        norm_s_interior(norm, d, g, z, n);
        if (mpfr_cmp(norm, radius) <= 0) {
            //printf("Solve Interior\n");
            solve_interior(s, d, g, n);
            solved = true;
        } else {
            shift_d(d, n, theta);
        }
    } else {
        //printf("Not SPD\n");
        shift_d(d, n, theta);
        // if norm_gn == 0:
        if (UNLIKELY(mpfr_zero_p(norm))) {
            //printf("gn == 0\n");
            unsigned long k = norm_s_hard(norm, d, g, z, n);
            if (mpfr_cmp(norm, radius) <= 0) {
                //printf("Solve Hard\n");
                solve_hard(s, d, g, z, n, k, radius, norm);
                solved = true;
                unshift_d(d, n, theta_copy);
            }
        }
    }

    if (!solved) {
        assert(mpfr_zero_p(min(d, n)));
        if (mpfr_zero_p(max(d, n))) {
            //printf("Solve Easy\n");
            // Have lambda = norm_g / radius here
            solve_easy(s, g, n, lambda);
            solved = true;
        } else {
            //printf("Solve General\n");
            iter = secular(d, g, z, n, radius, maxiter, lambda, norm, tmp);
            solve_general(s, d, g, n, lambda, norm);
            solved = true;
        }
        unshift_d(d, n, theta_copy);
    }
    assert(solved);
    //mpfr_printf("lambda: %Re\n", lambda);

    tmp_pop(tmp, theta_copy);
    tmp_pop(tmp, norm);
    tmp_pop(tmp, lambda);

    return iter;
}
