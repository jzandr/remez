#include "impl.h"

void args_rosenbrock_init(args_rosenbrock_ptr args, unsigned long n,
        mpfr_prec_t prec)
{
    args->zeros = vec_init(n, 1);
    vec_zeros(args->zeros, n);
    hydu_vec_init(args->a, n, prec);
}

void args_rosenbrock_clear(args_rosenbrock_ptr args, unsigned long n) {
    hydu_vec_clear(args->a, n);
    vec_clear(args->zeros, n);
}

static void rosenbrock(hydu_ptr res, const hydu_vec_ptr x, hydu_vec_ptr a,
        unsigned long n, tmp_ptr tmp)
{
    assert(n > 0);
    hydu_t u, v;
    hydu_tmp_push(u, tmp, hydu_get_prec(res));
    hydu_tmp_push(v, tmp, hydu_get_prec(res));

    for (unsigned long i = 0; i < n-1; i++) {
        hydu_t xi, xj, ai;
        hydu_vec_at(xi, x, i);
        hydu_vec_at(xj, x, i+1);
        hydu_vec_at(ai, a, i);

        hydu_sqr(u, xi, tmp);
        hydu_sub(u, xj, u);
        hydu_sqr(u, u, tmp);
        hydu_mul_ui(u, u, 100u);

        hydu_sub_ui(v, xi, 1u);
        hydu_sqr(v, v, tmp);

        hydu_add(ai, u, v);
    }

    hydu_sum(res, a, n-1);

    hydu_tmp_pop(tmp, v);
    hydu_tmp_pop(tmp, u);
}

// The const qualifiers as placed are useless to prevent modification,
// but just serve as documentation that we promise to not do so.
static void hess(mpfr_ptr f, mpfr_ptr *g, mpfr_t *H,
        mpfr_ptr *const x, mpfr_ptr **const Q, mpfr_ptr *const zeros,
        hydu_vec_ptr a, unsigned long n, tmp_ptr tmp)
{
    for (unsigned long i = 0; i < n; i++) {
        for (unsigned long j = i; j < n; j++) {
            hydu_vec_t v;
            hydu_vec_alias(v, x, Q[i], Q[j], zeros);

            hydu_t u;
            hydu_alias(u, f, g[i], g[j], H[i*n+j]);

            rosenbrock(u, v, a, n, tmp);
        }
    }
}

void hess_rosenbrock(mpfr_ptr f, mpfr_ptr *g, mpfr_t *H,
        mpfr_ptr *const x, mpfr_ptr **const Q_view,
        unsigned long n, void *args_void, tmp_ptr tmp)
{
    args_rosenbrock_ptr args = (args_rosenbrock_ptr) args_void;
    return hess(f, g, H, x, Q_view, args->zeros, args->a, n, tmp);
}

static void func(mpfr_ptr f,
        mpfr_ptr *const x, mpfr_ptr *const zeros,
        hydu_vec_ptr a, unsigned long n, tmp_ptr tmp)
{
    hydu_vec_t v;
    hydu_vec_alias(v, x, zeros, zeros, zeros);

    MPFR_DECL_INIT(f1, 1);
    MPFR_DECL_INIT(f2, 1);
    MPFR_DECL_INIT(f3, 1);

    hydu_t u;
    hydu_alias(u, f, f1, f2, f3);

    rosenbrock(u, v, a, n, tmp);
}

void func_rosenbrock(mpfr_ptr f, mpfr_ptr *const x,
        unsigned long n, void *args_void, tmp_ptr tmp)
{
    args_rosenbrock_ptr args = (args_rosenbrock_ptr) args_void;
    return func(f, x, args->zeros, args->a, n, tmp);
}

