#include "impl.h"

static mpfr_srcptr min(mpfr_ptr *r, unsigned long n) {
    assert(n > 0);
    mpfr_srcptr x = r[0];
    for (unsigned long i = 1; i < n; i++) {
        if (mpfr_cmp(r[i], x) < 0) {
            x = r[i];
        }
    }
    return x;
}

static mpfr_srcptr max(mpfr_ptr *r, unsigned long n) {
    assert(n > 0);
    mpfr_srcptr x = r[0];
    for (unsigned long i = 1; i < n; i++) {
        if (mpfr_cmp(r[i], x) > 0) {
            x = r[i];
        }
    }
    return x;
}

void remez_opts_init_default(remez_opts_ptr opts) {
    mpfr_init2(opts->alpha, 1);
    mpfr_init2(opts->beta, 1);
    mpfr_set_ui_2exp(opts->alpha, 1u, -1, MPFR_RNDN);
    mpfr_set_ui_2exp(opts->beta, 1u, -1, MPFR_RNDN);
}

void remez_opts_clear(remez_opts_ptr opts) {
    mpfr_clear(opts->alpha);
    mpfr_clear(opts->beta);
}

static unsigned long update_nodes(int sgn, mpfr_ptr threshold, mpfr_ptr *coeff,
        unsigned long n, args_tan_t args, tmp_ptr tmp)
{
    // Find extrema
    assert(sgn != 0);
    mpfr_prec_t prec = mpfr_get_prec(*coeff);
    mpfr_ptr u = tmp_push(tmp, prec);
    hydu_t v;
    hydu_tmp_push(v, tmp, prec);
    unsigned long nodes_updated = 0;
    for (unsigned long k = 1; k < n; k++) {
        hydu_t rk;
        hydu_vec_at(rk, args->residual, k);
        if ((sgn > 0 && mpfr_sgn(rk->_3) >= 0) ||
                (sgn < 0 && mpfr_sgn(rk->_3) <= 0))
        {
            printf("Wrong curvature. Continuing...\n");
            continue;
        }
        mpfr_div(u, rk->_1, rk->_3, MPFR_RNDN);
        mpfr_sub(u, args->nodes[k], u, MPFR_RNDN);
        if (mpfr_cmp(u, args->nodes[k-1]) <= 0) {
            printf("Maxima too far left. Continuing...\n");
            continue;
        }
        if (mpfr_cmp(u, args->nodes[k+1]) >= 0) {
            printf("Maxima too far right. Continuing...\n");
            continue;
        }
        {
            // Eval rel err
            MPFR_DECL_INIT(zero, 1);
            mpfr_set_zero(zero, 0);

            MPFR_DECL_INIT(one, 1);
            mpfr_set_ui(one, 1u, MPFR_RNDN);

            hydu_t xk;
            hydu_alias(xk, u, one, one, zero);
            hydu_set_zero(v);

            cont_frac_tan_rel_err(v, xk, coeff, args->zeros, n, tmp);
            if (k & 1) {
                hydu_neg(v, v);
            }
        }
        //mpfr_sub(u, v->_0, rk->_0, MPFR_RNDN);
        hydu_sub(v, v, rk);
        if (sgn < 0) {
            hydu_neg(v, v);
        }
        if (mpfr_sgn(v->_0) <= 0) {
            printf("Bad guess. Continuing...\n");
            continue;
        }
        if (mpfr_cmp(v->_0, threshold) < 0) {
            printf("Improvement too small. Continuing...\n");
            continue;
        }
        printf("Taking the step.\n");
        mpfr_set(args->nodes[k], u, MPFR_RNDN);
        nodes_updated++;
    }
    hydu_tmp_pop(tmp, v);
    tmp_pop(tmp, u);
    return nodes_updated;
}

void remez(mpfr_ptr *coeff, mpfr_ptr *nodes, unsigned long n, tmp_ptr tmp,
        remez_opts_srcptr ropts, unsigned long maxiter, logging_ptr logging)
{
    if (UNLIKELY(n == 0)) return;
    mpfr_prec_t prec = mpfr_get_prec(*coeff);

    tr_opts_t opts;
    tr_opts_init_default(opts, n, prec);
    tr_work_t work;
    tr_work_init_default(work, n, prec);

    mpfr_set_zero(coeff[0], 0);
    for (unsigned long i = 1; i < n; i++) {
        mpfr_set_ui(coeff[i], 2 * i + 1, MPFR_RNDN);
    }

    args_tan_t args;
    args_tan_init(args, n, prec);
    mpfr_ptr *args_nodes = args->nodes;
    args->nodes = nodes;
    chebyshev_nodes_half(args->nodes, n);
    // mul by b

    mpfr_ptr u = tmp_push(tmp, prec);
    mpfr_ptr v = tmp_push(tmp, prec);
    mpfr_ptr w = tmp_push(tmp, prec);

    for (logging->step = 0; logging->step < maxiter; logging->step++) {
        printf("\nStep %lu\n", logging->step);
        printf("coeff:\n");
        vec_dump(coeff, n);
        printf("nodes:\n");
        vec_dump(nodes, n+1);

        trust_region_step(hess_tan, func_tan,
                args, coeff, n, opts, work, tmp, logging);
        residuals_tan(coeff, n, args, tmp);

        printf("residual:\n");
        //hydu_vec_dump(args->residual, n+1);
        vec_dump(args->residual->_0, n+1);
        mpfr_srcptr r_min = min(args->residual->_0, n+1);
        mpfr_srcptr r_max = max(args->residual->_0, n+1);
        mpfr_printf("r_min: % .8Re\n", r_min);
        mpfr_printf("r_max: % .8Re\n", r_max);
        logging->residual_min[logging->step] = mpfr_get_d(r_min, MPFR_RNDN);
        logging->residual_max[logging->step] = mpfr_get_d(r_max, MPFR_RNDN);

        if (mpfr_sgn(r_min) > 0 && mpfr_sgn(r_max) > 0) {
            mpfr_set(u, r_min, MPFR_RNDN);
            mpfr_set(v, r_max, MPFR_RNDN);
        } else if (mpfr_sgn(r_min) < 0 && mpfr_sgn(r_max) < 0) {
            mpfr_set(u, r_max, MPFR_RNDN);
            mpfr_set(v, r_min, MPFR_RNDN);
            mpfr_neg(u, u, MPFR_RNDN);
            mpfr_neg(v, v, MPFR_RNDN);
        } else {
            printf("Different signs. Continuing...\n");
            logging->nodes_updated[logging->step] = 0;
            continue;
        }
        assert(mpfr_sgn(u) > 0);
        assert(mpfr_sgn(v) > 0);
        int sgn = mpfr_sgn(r_min);
        
        mpfr_mul(w, v, ropts->alpha, MPFR_RNDN);
        if (mpfr_cmp(u, w) < 0) {
            printf("Too far apart. Continuing...\n");
            logging->nodes_updated[logging->step] = 0;
            continue;
        }

        mpfr_sub(w, v, u, MPFR_RNDN);
        mpfr_printf("diff: % .8Re\n", w);
        mpfr_div(w, w, ropts->beta, MPFR_RNDN);

        printf("Could update nodes...\n");
        unsigned long nodes_updated = update_nodes(sgn, w, coeff, n, args, tmp);
        logging->nodes_updated[logging->step] = nodes_updated;

        //logging->step++;
    }

    tmp_pop(tmp, w);
    tmp_pop(tmp, v);
    tmp_pop(tmp, u);

    args->nodes = args_nodes;
    args_tan_clear(args, n);
    tr_work_clear(work, n);
    tr_opts_clear(opts);
}
