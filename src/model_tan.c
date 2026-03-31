#include "impl.h"

ATTR_HOT static void cont_frac_tan_tail(hydu_ptr w, const hydu_ptr x,
        const hydu_vec_ptr c, unsigned long n, tmp_t tmp)
{
    assert(n > 0);
    mpfr_prec_t prec = hydu_get_prec(w);
    hydu_t xx, v;
    hydu_tmp_push(xx, tmp, prec);
    hydu_tmp_push(v, tmp, prec);

    hydu_sqr(xx, x, tmp);
    for (unsigned long i = n; i --> 1; ) {
        hydu_t ci;
        hydu_vec_at(ci, c, i);

        hydu_sub(v, ci, w);
        hydu_div(w, xx, v, tmp);
    }

    hydu_tmp_pop(tmp, v);
    hydu_tmp_pop(tmp, xx);
}

ATTR_HOT /*static*/ void cont_frac_tan(hydu_ptr w, const hydu_ptr x,
        const hydu_vec_ptr c, unsigned long n, tmp_t tmp)
{
    assert(n > 0);
    mpfr_prec_t prec = hydu_get_prec(w);
    cont_frac_tan_tail(w, x, c, n, tmp);

    hydu_t v;
    hydu_tmp_push(v, tmp, prec);
    hydu_t c0;
    hydu_vec_at(c0, c, 0);

    hydu_sub(v, c0, w);
    hydu_add_ui(v, v, 1u);
    hydu_div(w, x, v, tmp);

    hydu_tmp_pop(tmp, v);
}

ATTR_HOT static void cont_frac_tan_rel_err_aux(hydu_ptr w, const hydu_ptr x,
        const hydu_ptr t, const hydu_vec_ptr c, unsigned long n, tmp_t tmp)
{
    assert(n > 0);
    mpfr_prec_t prec = hydu_get_prec(w);
    cont_frac_tan_tail(w, x, c, n, tmp);

    hydu_t u, v;
    hydu_tmp_push(u, tmp, prec);
    hydu_tmp_push(v, tmp, prec);
    hydu_t c0;
    hydu_vec_at(c0, c, 0);

    hydu_sub(w, c0, w);
    //hydu_tan_tail(v, x, tmp);
    hydu_sub(v, t, w);
    hydu_add_ui(u, w, 1u);
    hydu_div(w, v, u, tmp);

    hydu_tmp_pop(tmp, v);
    hydu_tmp_pop(tmp, u);
}

ATTR_HOT void cont_frac_tan_rel_err(hydu_ptr w, const hydu_ptr x,
        mpfr_ptr *const c, mpfr_ptr *const zeros, unsigned long n, tmp_t tmp)
{
    assert(n > 0);
    mpfr_prec_t prec = hydu_get_prec(w);

    hydu_t t;
    hydu_tmp_push(t, tmp, prec);

    hydu_tan_tail(t, x, tmp);

    hydu_vec_t c_lift;
    hydu_vec_alias(c_lift, c, zeros, zeros, zeros);

    hydu_set_zero(w);
    cont_frac_tan_rel_err_aux(w, x, t, c_lift, n, tmp);

    hydu_tmp_pop(tmp, t);
}

ATTR_HOT static void cost_function_tan(hydu_ptr var, const hydu_vec_ptr x,
        const hydu_vec_ptr t, const hydu_vec_ptr c, hydu_vec_ptr r,
        unsigned long n, tmp_ptr tmp)
{
    assert(n > 0);
    mpfr_prec_t prec = hydu_get_prec(var);

    for (unsigned long k = 0; k <= n; k++) {
        hydu_t xk, tk, rk;
        hydu_vec_at(xk, x, k);
        hydu_vec_at(tk, t, k);
        hydu_vec_at(rk, r, k);
        hydu_set_zero(rk);

        cont_frac_tan_rel_err_aux(rk, xk, tk, c, n, tmp);
        //mpfr_printf("r_%ld: % Re\n", k, rk->_0);
        if (k & 1) {
            hydu_neg(rk, rk);
        }
        if (k > 0) {
            hydu_mul_2ui(rk, rk, 1u);
        }
    }

    hydu_t mean;
    hydu_tmp_push(mean, tmp, 2 * prec);
    hydu_sum(mean, r, 1+n);
    hydu_div_ui(mean, mean, 2 * n + 1);
    //mpfr_printf("mean: %Re\n", mean->_0);

    for (unsigned long k = 0; k <= n; k++) {
        hydu_t rk;
        hydu_vec_at(rk, r, k);
        if (k > 0) {
            hydu_div_2ui(rk, rk, 1u);
        }
        hydu_sub(rk, rk, mean);
        hydu_sqr(rk, rk, tmp);
        if (k > 0) {
            hydu_mul_2ui(rk, rk, 1u);
        }
    }

    hydu_sum(var, r, 1+n);

    hydu_tmp_pop(tmp, mean);
}

void args_tan_init(args_tan_ptr args, unsigned long n, mpfr_prec_t prec) {
    args->nodes = vec_init(n+1, prec);
    args->zeros = vec_init(n+1, 1);
    vec_zeros(args->zeros, n+1);
    hydu_vec_init(args->target, n+1, prec);
    hydu_vec_init(args->residual, n+1, prec);
}

void args_tan_clear(args_tan_ptr args, unsigned long n) {
    hydu_vec_clear(args->residual, n+1);
    hydu_vec_clear(args->target, n+1);
    vec_clear(args->zeros, n+1);
    vec_clear(args->nodes, n+1);
}

ATTR_HOT static void call_hess_tan_aux(mpfr_ptr f, mpfr_ptr *g, mpfr_t *H,
        mpfr_ptr *const x, mpfr_ptr *const c, mpfr_ptr **const Q,
        mpfr_ptr *const zeros, hydu_vec_ptr t, hydu_vec_ptr r,
        unsigned long n, tmp_ptr tmp)
{
    MPFR_DECL_INIT(zero, 1);
    mpfr_set_zero(zero, 0);

    for (unsigned long k = 0; k <= n; k++) {
        hydu_t tk;
        hydu_vec_at(tk, t, k);
        
        hydu_t xk;
        hydu_alias(xk, x[k], zero, zero, zero);

        hydu_tan_tail(tk, xk, tmp);
    }

    for (unsigned long i = 0; i < n; i++) {
        for (unsigned long j = i; j < n; j++) {
            hydu_vec_t c_lift;
            hydu_vec_alias(c_lift, c, Q[i], Q[j], zeros);

            hydu_vec_t x_lift;
            hydu_vec_alias(x_lift, x, zeros, zeros, zeros);

            hydu_t var;
            hydu_alias(var, f, g[i], g[j], H[i*n+j]);

            cost_function_tan(var, x_lift, t, c_lift, r, n, tmp);
        }
    }
}

ATTR_HOT void hess_tan(mpfr_ptr f, mpfr_ptr *g, mpfr_t *H,
        mpfr_ptr *const x, mpfr_ptr **const Q_view,
        unsigned long n, void *args_void, tmp_ptr tmp)
{
    args_tan_ptr args = (args_tan_ptr) args_void;
    return call_hess_tan_aux(f, g, H, args->nodes, x, Q_view,
            args->zeros, args->target, args->residual, n, tmp);
}

ATTR_HOT static void call_func_tan_aux(mpfr_ptr f,
        mpfr_ptr *const x, mpfr_ptr *const c,
        mpfr_ptr *const zeros, hydu_vec_ptr t, hydu_vec_ptr r,
        unsigned long n, tmp_ptr tmp)
{
    MPFR_DECL_INIT(zero, 1);
    mpfr_set_zero(zero, 0);

    for (unsigned long k = 0; k <= n; k++) {
        hydu_t tk;
        hydu_vec_at(tk, t, k);
        
        hydu_t xk;
        hydu_alias(xk, x[k], zero, zero, zero);

        hydu_tan_tail(tk, xk, tmp);
    }

    hydu_vec_t c_lift;
    hydu_vec_alias(c_lift, c, zeros, zeros, zeros);

    hydu_vec_t x_lift;
    hydu_vec_alias(x_lift, x, zeros, zeros, zeros);

    MPFR_DECL_INIT(f1, 1);
    MPFR_DECL_INIT(f2, 1);
    MPFR_DECL_INIT(f3, 1);

    hydu_t var;
    hydu_alias(var, f, f1, f2, f3);

    cost_function_tan(var, x_lift, t, c_lift, r, n, tmp);
}

ATTR_HOT void func_tan(mpfr_ptr f, mpfr_ptr *const x,
        unsigned long n, void *args_void, tmp_ptr tmp)
{
    args_tan_ptr args = (args_tan_ptr) args_void;
    return call_func_tan_aux(f, args->nodes, x, args->zeros,
            args->target, args->residual, n, tmp);
}

void residuals_tan(mpfr_ptr *const coeff, unsigned long n,
        args_tan_ptr args, tmp_ptr tmp)
{
    MPFR_DECL_INIT(zero, 1);
    mpfr_set_zero(zero, 0);

    MPFR_DECL_INIT(one, 1);
    mpfr_set_ui(one, 1u, MPFR_RNDN);
        
    for (unsigned long k = 0; k <= n; k++) {
        hydu_t xk, rk;
        hydu_alias(xk, args->nodes[k], one, one, zero);
        hydu_vec_at(rk, args->residual, k);
        hydu_set_zero(rk);

        cont_frac_tan_rel_err(rk, xk, coeff, args->zeros, n, tmp);
        if (k & 1) {
            hydu_neg(rk, rk);
        }
    }
}
