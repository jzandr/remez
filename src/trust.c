#include "impl.h"

static void modified_abs(mpfr_ptr *b, mpfr_ptr *d, mpfr_t *H, unsigned long n,
        mpfr_srcptr cond_max, tmp_ptr tmp)
{
    assert(n > 0);
    mpfr_srcptr max = H[0*n+0];
    assert(!mpfr_nan_p(max));
    for (unsigned long i = 1; i < n; i++) {
        assert(!mpfr_nan_p(H[i*n+i]));
        if (mpfr_cmpabs(H[i*n+i], max) > 0) {
            max = H[i*n+i];
        }
    }
    assert(!mpfr_inf_p(max));
    if (UNLIKELY(mpfr_zero_p(max))) {
        for (unsigned long i = 0; i < n; i++) {
            mpfr_set_ui(b[i], 1u, MPFR_RNDN);
            mpfr_set_zero(d[i], 0);
        }
    } else {
        mpfr_ptr delta = tmp_push(tmp, mpfr_get_prec(*H));
        mpfr_div(delta, max, cond_max, MPFR_RNDN);
        MPFR_DECL_INIT(one, 1);
        mpfr_set_ui(one, 1u, MPFR_RNDN);
        for (unsigned long i = 0; i < n; i++) {
            if (mpfr_cmpabs(H[i*n+i], delta) < 0) {
                mpfr_set(b[i], delta, MPFR_RNDN);
                mpfr_div(d[i], H[i*n+i], delta, MPFR_RNDN);
            } else {
                mpfr_abs(b[i], H[i*n+i], MPFR_RNDN);
                mpfr_copysign(d[i], one, H[i*n+i], MPFR_RNDN);
            }
            mpfr_sqrt(b[i], b[i], MPFR_RNDN);
        }
        tmp_pop(tmp, delta);
    }
}

static void update_radius(mpfr_ptr radius, mpfr_srcptr rho,
        mpfr_srcptr eta, mpfr_srcptr increase_max, 
        mpfr_srcptr s_norm, mpfr_srcptr g_hat, mpfr_srcptr H_hat,
        tmp_ptr tmp)
{
    mpfr_prec_t prec = mpfr_get_prec(rho);
    mpfr_ptr u = tmp_push(tmp, prec);
    mpfr_ptr v = tmp_push(tmp, prec);

    mpfr_sub_ui(u, rho, 1u, MPFR_RNDN);
    mpfr_sub_ui(v, eta, 1u, MPFR_RNDN);
    mpfr_div(u, u, v, MPFR_RNDN);
    mpfr_add(v, g_hat, H_hat, MPFR_RNDN);
    mpfr_mul(u, u, v, MPFR_RNDN);

    mpfr_ptr radius_next = u;

    mpfr_mul(v, increase_max, u, MPFR_RNDN);
    if (mpfr_cmp_ui(rho, 1u) >= 0 || mpfr_cmp(H_hat, v) < 0) {
        mpfr_mul(radius_next, increase_max, s_norm, MPFR_RNDN);
    } else {
        mpfr_ptr x = tmp_push(tmp, prec);
        mpfr_ptr y = tmp_push(tmp, prec);

        mpfr_div_2ui(v, H_hat, 1u, MPFR_RNDN);

        mpfr_mul(x, u, g_hat, MPFR_RNDN);
        mpfr_sqr(y, v, MPFR_RNDN);
        mpfr_add(x, x, y, MPFR_RNDN);
        assert(mpfr_sgn(x) >= 0);
        mpfr_sqrt(x, x, MPFR_RNDN);

        mpfr_ptr alpha = v;

        if (mpfr_sgn(v) >= 0) {
            mpfr_add(x, v, x, MPFR_RNDN);
            mpfr_div(alpha, g_hat, x, MPFR_RNDN);
            mpfr_neg(alpha, alpha, MPFR_RNDN);
        } else {
            mpfr_sub(x, v, x, MPFR_RNDN);
            mpfr_div(alpha, x, u, MPFR_RNDN);
        }

        if (mpfr_cmp(alpha, increase_max) < 0) {
            mpfr_mul(radius_next, alpha, s_norm, MPFR_RNDN);
        } else {
            mpfr_mul(radius_next, increase_max, s_norm, MPFR_RNDN);
        }

        tmp_pop(tmp, y);
        tmp_pop(tmp, x);
    }

    if (mpfr_cmp(rho, eta) < 0 || mpfr_cmp(radius_next, radius) > 0) {
        mpfr_set(radius, radius_next, MPFR_RNDN);
    }

    tmp_pop(tmp, v);
    tmp_pop(tmp, u);
}

void tr_opts_init_default(tr_opts_ptr opts, unsigned long n, mpfr_prec_t prec) {
    mpfr_init2(opts->eta_successful, prec);
    mpfr_init2(opts->eta_very_successful, prec);
    mpfr_init2(opts->increase_max, prec);
    mpfr_init2(opts->cond_max, prec);

    mpfr_set_ui_2exp(opts->eta_successful, 1u, -3, MPFR_RNDN);
    mpfr_set_ui_2exp(opts->eta_very_successful, 7u, -3, MPFR_RNDN);
    mpfr_set_ui(opts->increase_max, 2u, MPFR_RNDN);
    mpfr_set_ui_2exp(opts->cond_max, 1u, prec/2, MPFR_RNDN);

    opts->maxiter_outer = 100u * n;
    opts->maxiter_inner = 20u * n;
}

void tr_opts_clear(tr_opts_ptr opts) {
    mpfr_clear(opts->eta_successful);
    mpfr_clear(opts->eta_very_successful);
    mpfr_clear(opts->increase_max);
    mpfr_clear(opts->cond_max);
}

void tr_work_init_default(tr_work_ptr work, unsigned long n, mpfr_prec_t prec) {
    mpfr_init2(work->radius, prec);
    mpfr_set_ui(work->radius, 1u, MPFR_RNDN);
    work->Q = mat_init(n, prec);
    mat_eye(work->Q, n);
    work->Q_view = mat_view_init(work->Q, n);
    mpfr_init2(work->f, prec);
    work->g = vec_init(n, prec);
    work->H = mat_init(n, prec);
    work->b = vec_init(n, prec);
    work->d = vec_init(n, prec);
    work->s = vec_init(n, prec);
    work->z = vec_init(n, 2 * prec);
}

void tr_work_clear(tr_work_ptr work, unsigned long n) {
    mpfr_clear(work->radius);
    mat_clear(work->Q, n);
    mat_view_clear(work->Q_view);
    mpfr_clear(work->f);
    vec_clear(work->g, n);
    mat_clear(work->H, n);
    vec_clear(work->b, n);
    vec_clear(work->d, n);
    vec_clear(work->s, n);
    vec_clear(work->z, n);
}

static void B_rsqrt_dot(mpfr_ptr *y, mpfr_ptr *b, mpfr_ptr *x, unsigned long n) {
    for (unsigned long i = 0; i < n; i++) {
        mpfr_div(y[i], x[i], b[i], MPFR_RNDN);
    }
}

static void hats(mpfr_ptr s_norm, mpfr_ptr g_hat, mpfr_ptr H_hat,
        mpfr_ptr *s, mpfr_ptr *g, mpfr_ptr *d, mpfr_ptr *z, unsigned long n)
{
    for (unsigned long i = 0; i < n; i++) {
        mpfr_sqr(z[i], s[i], MPFR_RNDN);
    }
    mpfr_sum(s_norm, z, n, MPFR_RNDN);
    mpfr_sqrt(s_norm, s_norm, MPFR_RNDN);

    for (unsigned long i = 0; i < n; i++) {
        mpfr_mul(z[i], z[i], d[i], MPFR_RNDN);
    }
    mpfr_sum(H_hat, z, n, MPFR_RNDN);
    mpfr_div_2ui(H_hat, H_hat, 1u, MPFR_RNDN);

    for (unsigned long i = 0; i < n; i++) {
        mpfr_mul(z[i], g[i], s[i], MPFR_RNDN);
    }
    mpfr_sum(g_hat, z, n, MPFR_RNDN);
}

bool trust_region_step(hess_ptr hess, func_ptr func, void *args,
        mpfr_ptr *x, unsigned long n, tr_opts_srcptr opts,
        tr_work_ptr work, tmp_ptr tmp, logging_ptr logging)
{
    if (UNLIKELY(n == 0)) return false;
    mpfr_prec_t prec = mpfr_get_prec(*x);

    mpfr_ptr s_norm = tmp_push(tmp, prec);
    mpfr_ptr g_hat = tmp_push(tmp, prec);
    mpfr_ptr H_hat = tmp_push(tmp, prec);
    mpfr_ptr rho = tmp_push(tmp, prec);
    mpfr_ptr u = tmp_push(tmp, prec);

    mpfr_ptr radius = work->radius;
    mpfr_t *Q = work->Q;
    mpfr_ptr **Q_view = work->Q_view;
    mpfr_ptr f = work->f;
    mpfr_ptr *g = work->g;
    mpfr_t *H = work->H;
    mpfr_ptr *b = work->b;
    mpfr_ptr *d = work->d;
    mpfr_ptr *s = work->s;
    mpfr_ptr *z = work->z;

    bool success = false;
    {
        hess(f, g, H, x, Q_view, n, args, tmp);
        jacobi_sweep_balanced(H, Q, g, n, tmp);
        bunch(H, Q, g, n, tmp);

        double func_prev;
        {
            // log(sqrt(cost_function / n))
            // so log(stdard_deviation) instead of log(variance)
            mpfr_div_ui(u, f, n, MPFR_RNDN);
            mpfr_sqrt(u, u, MPFR_RNDN);
            mpfr_log(u, u, MPFR_RNDN);
            func_prev = mpfr_get_d(u, MPFR_RNDN);

            // Upper bound of condition number of R
            cond_2_R_sub_1(u, H, s, z, n, tmp);
            double cond_R = mpfr_get_d(u, MPFR_RNDN);
            logging->cond_R[logging->step] = cond_R;

            // Condition number of D
            mpfr_srcptr max = H[0*n+0];
            mpfr_srcptr min = H[0*n+0];
            for (unsigned long i = 1; i < n; i++) {
                mpfr_srcptr x = H[i*n+i];
                if (mpfr_cmpabs(x, max) > 0) {
                    max = x;
                } else if (mpfr_cmpabs(x, min) < 0) {
                    min = x;
                }
            }
            mpfr_div(u, max, min, MPFR_RNDN);
            mpfr_abs(u, u, MPFR_RNDN);
            double cond_D = mpfr_get_d(u, MPFR_RNDN);
            logging->cond_D[logging->step] = cond_D;
        }

        modified_abs(b, d, H, n, opts->cond_max, tmp);
        R_T_inv_dot(g, H, g, z, n);
        B_rsqrt_dot(g, b, g, n);

        unsigned long iter;
        iter = diagonal_problem(s, d, g, z, n, radius, opts->maxiter_inner, tmp);
        logging->inner_iter[logging->step] = iter;
        hats(s_norm, g_hat, H_hat, s, g, d, z, n);

        B_rsqrt_dot(s, b, s, n);
        R_inv_dot(g, H, s, z, n);
        Q_inv_dot(s, Q, g, z, n);

        for (unsigned long i = 0; i < n; i++) {
            mpfr_add(d[i], x[i], s[i], MPFR_RNDN);
        }
        func(rho, d, n, args, tmp);
        double func_next;
        {
            mpfr_div_ui(u, rho, n, MPFR_RNDN);
            mpfr_sqrt(u, u, MPFR_RNDN);
            mpfr_log(u, u, MPFR_RNDN);
            func_next = mpfr_get_d(u, MPFR_RNDN);
        }
        mpfr_sub(rho, rho, f, MPFR_RNDN);
        mpfr_add(u, g_hat, H_hat, MPFR_RNDN);
        mpfr_div(rho, rho, u, MPFR_RNDN);

        if (1) {
            mpfr_printf("%3ld, f: % .8Re, ", logging->step, f);
            if (mpfr_cmp(rho, opts->eta_very_successful) >= 0) {
                printf("Very Successful\n");
            } else if (mpfr_cmp(rho, opts->eta_successful) >= 0) {
                printf("Successful\n");
            } else {
                printf("Unsuccessful\n");
            }
        }

        if (mpfr_cmp(rho, opts->eta_successful) >= 0) {
            success = true;
            for (unsigned long i = 0; i < n; i++) {
                mpfr_set(x[i], d[i], MPFR_RNDN);
            }
        }

        {
            double radius_d = mpfr_get_d(radius, MPFR_RNDN);
            logging->radius[logging->step] = radius_d;

            double rho_d = mpfr_get_d(rho, MPFR_RNDN);
            logging->rho[logging->step] = rho_d;

            if (success) {
                logging->variance[logging->step] = func_next;
            } else {
                logging->variance[logging->step] = func_prev;
            }
        }

        update_radius(radius, rho, opts->eta_very_successful,
                opts->increase_max, s_norm, g_hat, H_hat, tmp);
    }

    tmp_pop(tmp, u);
    tmp_pop(tmp, rho);
    tmp_pop(tmp, H_hat);
    tmp_pop(tmp, g_hat);
    tmp_pop(tmp, s_norm);

    return success;
}
