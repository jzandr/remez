#include "impl.h"

void rosenbrock(hydu_ptr res, const hydu_vec_ptr x, hydu_vec_ptr a,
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
void call_hess(mpfr_ptr f, mpfr_ptr *g, mpfr_t *H,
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

void call_func(mpfr_ptr f,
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
                //mpfr_set_ui(d[i], 1u, MPFR_RNDN);
                //assert(mpfr_sgn(H[i*n+i]) != 0);
                //if (mpfr_sgn(H[i*n+i]) < 0) {
                //    mpfr_neg(d[i], d[i], MPFR_RNDN);
                //}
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
    //mpfr_ptr c = tmp_push(tmp, prec);
    mpfr_ptr alpha = tmp_push(tmp, prec);

    mpfr_sub_ui(u, rho, 1u, MPFR_RNDN);
    mpfr_sub_ui(v, eta, 1u, MPFR_RNDN);
    mpfr_div(u, u, v, MPFR_RNDN);
    mpfr_add(v, g_hat, H_hat, MPFR_RNDN);
    mpfr_mul(u, u, v, MPFR_RNDN);

    {
        printf("\nrho: "), mpfr_printf("% Re\n", rho);
        printf("eta: "), mpfr_printf("% Re\n", eta);
        printf("s_norm: "), mpfr_printf("% Re\n", s_norm);
        printf("g_hat: "), mpfr_printf("% Re\n", g_hat);
        printf("H_hat: "), mpfr_printf("% Re\n", H_hat);
        printf("u: "), mpfr_printf("% Re\n", u);
    }

    mpfr_mul(v, increase_max, u, MPFR_RNDN);
    if (mpfr_cmp_ui(rho, 1u) >= 0 || mpfr_cmp(H_hat, v) < 0) {
        printf("Case shortcut\n");
        mpfr_set(alpha, increase_max, MPFR_RNDN);
    } else {
        printf("Case quadratic\n");
        mpfr_ptr x = tmp_push(tmp, prec);
        mpfr_ptr y = tmp_push(tmp, prec);

        mpfr_div_2ui(v, H_hat, 1u, MPFR_RNDN);

        mpfr_mul(x, u, g_hat, MPFR_RNDN);
        printf("\nx:\n"), mpfr_printf("% Re\n", x);
        mpfr_sqr(y, v, MPFR_RNDN);
        printf("\ny:\n"), mpfr_printf("% Re\n", y);
        mpfr_add(x, x, y, MPFR_RNDN);

        assert(mpfr_sgn(x) >= 0);
        printf("\nbefore sqrt:\n"), mpfr_printf("% Re\n", x);

        mpfr_sqrt(x, x, MPFR_RNDN);


        if (mpfr_sgn(v) >= 0) {
            printf("sgn(v) >= 0\n");
            mpfr_add(x, v, x, MPFR_RNDN);
            mpfr_div(alpha, g_hat, x, MPFR_RNDN);
            mpfr_neg(alpha, alpha, MPFR_RNDN);
        } else {
            printf("sgn(v) < 0\n");
            mpfr_sub(x, v, x, MPFR_RNDN);
            mpfr_div(alpha, x, u, MPFR_RNDN);
        }

        if (mpfr_cmp(alpha, increase_max) > 0) {
            printf("increases bounded\n");
            mpfr_set(alpha, increase_max, MPFR_RNDN);
        }

        tmp_pop(tmp, y);
        tmp_pop(tmp, x);
    }

    printf("\nalpha:\n"), mpfr_printf("% Re\n", alpha);

    mpfr_mul(u, alpha, s_norm, MPFR_RNDN);

    if (mpfr_cmp(rho, eta) >= 0) {
        if (mpfr_cmp(u, radius) > 0) {
            mpfr_set(radius, u, MPFR_RNDN);
        }
    } else {
        mpfr_set(radius, u, MPFR_RNDN);
    }

    tmp_pop(tmp, alpha);
    //tmp_pop(tmp, c);
    tmp_pop(tmp, v);
    tmp_pop(tmp, u);
}

void trust_region_rosen(mpfr_ptr *x, unsigned long n, tmp_ptr tmp) {
    if (UNLIKELY(n == 0)) return;
    mpfr_prec_t prec = mpfr_get_prec(*x);

    mpfr_t *Q = mat_init(n, prec);
    mat_eye(Q, n);
    mpfr_ptr **Q_view = mat_view_init(Q, n);

    mpfr_ptr f = tmp_push(tmp, prec);
    mpfr_ptr *g = vec_init(n, prec);
    mpfr_t *H = mat_init(n, prec);

    mpfr_ptr *zeros = vec_init(n, 1);
    vec_zeros(zeros, n);

    hydu_vec_t a;
    hydu_vec_init(a, n, prec);

    mpfr_ptr *b = vec_init(n, prec);
    //mpfr_ptr *g = vec_init(n, prec);
    mpfr_ptr *d = vec_init(n, prec);
    mpfr_ptr *s = vec_init(n, prec);
    mpfr_ptr *z = vec_init(n, 2 * prec);

    mpfr_ptr radius = tmp_push(tmp, prec);
    mpfr_set_ui(radius, 1u, MPFR_RNDN);

    mpfr_ptr eta_successful = tmp_push(tmp, prec);
    mpfr_set_ui_2exp(eta_successful, 1u, -3, MPFR_RNDN);

    mpfr_ptr eta_very_successful = tmp_push(tmp, prec);
    mpfr_set_ui_2exp(eta_very_successful, 7u, -3, MPFR_RNDN);

    mpfr_ptr increase_max = tmp_push(tmp, prec);
    mpfr_set_ui(increase_max, 2u, MPFR_RNDN);

    mpfr_ptr cond_max = tmp_push(tmp, prec);
    mpfr_set_ui_2exp(cond_max, 1u, prec/2, MPFR_RNDN);

    mpfr_ptr s_norm = tmp_push(tmp, prec);
    mpfr_ptr g_hat = tmp_push(tmp, prec);
    mpfr_ptr H_hat = tmp_push(tmp, prec);
    mpfr_ptr rho = tmp_push(tmp, prec);
    mpfr_ptr u = tmp_push(tmp, prec);

    unsigned long maxiter = 34;
    unsigned long maxiter_inner = 20;

    for (unsigned long iter = 0; iter < maxiter; iter++) {
        {
            printf("\n\n# Step %ld\n", iter);
        }

        call_hess(f, g, H, x, Q_view, zeros, a, n, tmp);
        {
            printf("\nx:\n"), vec_dump(x, n);
            printf("\nx0:\n"), mpfr_printf("% Re\n", x[0]);
            printf("\nx1:\n"), mpfr_printf("% Re\n", x[1]);
            printf("\nf:\n"), mpfr_printf("% Re\n", f);
            printf("\ng:\n"), vec_dump(g, n);
            printf("\nH:\n"), mat_dump(H, n);
        }

        // Temporarily reverse the rotation, until we can rotate g in the decomp
        Q_inv_dot(s, Q, g, z, n);
        for (unsigned long i = 0; i < n; i++) {
            mpfr_set(g[i], s[i], MPFR_RNDN);
        }
        {
            printf("\ng:\n"), vec_dump(g, n);
        }

        jacobi_sweep_balanced(H, Q, NULL, n, tmp);
        bunch(H, Q, NULL, n, tmp);
        {
            printf("\nR:\n"), mat_dump(H, n);
            printf("\nQ:\n"), mat_dump(Q, n);
        }

        modified_abs(b, d, H, n, cond_max, tmp);
        {
            printf("\nb:\n"), vec_dump(b, n);
            printf("\nd:\n"), vec_dump(d, n);
        }

        Q_T_inv_dot(s, Q, g, z, n);
        R_T_inv_dot(g, H, s, z, n);
        // TODO: Function
        for (unsigned long i = 0; i < n; i++) {
            mpfr_div(g[i], g[i], b[i], MPFR_RNDN);
        }
        {
            printf("\ng:\n"), vec_dump(g, n);
        }

        diagonal_problem(s, d, g, z, n, radius, maxiter_inner, tmp);
        {
            printf("\ns:\n"), vec_dump(s, n);
            //printf("\ng:\n"), vec_dump(g, n);
            //printf("\nd:\n"), vec_dump(d, n);
        }
        // d gets clobered...
        // TODO: better
        modified_abs(b, d, H, n, cond_max, tmp);

        // Calculate these in diagonal_problem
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
        {
            printf("\ns_norm:\n"), mpfr_printf("% Re\n", s_norm);
            printf("\ng_hat:\n"), mpfr_printf("% Re\n", g_hat);
            printf("\nH_hat:\n"), mpfr_printf("% Re\n", H_hat);
        }

        for (unsigned long i = 0; i < n; i++) {
            mpfr_div(s[i], s[i], b[i], MPFR_RNDN);
        }
        R_inv_dot(g, H, s, z, n);
        Q_inv_dot(s, Q, g, z, n);
        {
            printf("\ns:\n"), vec_dump(s, n);
        }

        for (unsigned long i = 0; i < n; i++) {
            mpfr_add(d[i], x[i], s[i], MPFR_RNDN);
        }
        call_func(rho, d, zeros, a, n, tmp);
        {
            printf("\nfunc(x+s):\n"), mpfr_printf("% Re\n", rho);
        }
        mpfr_sub(rho, rho, f, MPFR_RNDN);
        {
            printf("\nfunc(x+s)-f:\n"), mpfr_printf("% Re\n", rho);
        }
        mpfr_add(u, g_hat, H_hat, MPFR_RNDN);
        {
            printf("\nghat+Hhat:\n"), mpfr_printf("% Re\n", u);
        }
        mpfr_div(rho, rho, u, MPFR_RNDN);
        {
            printf("\nrho:\n"), mpfr_printf("% Re\n", rho);
        }

        if (mpfr_cmp(rho, eta_successful) >= 0) {
            for (unsigned long i = 0; i < n; i++) {
                mpfr_set(x[i], d[i], MPFR_RNDN);
            }
        }
        {
            printf("\nx:\n"), vec_dump(x, n);
        }

        if (mpfr_cmp(rho, eta_very_successful) >= 0) {
            printf("Very Successful\n");
        } else if (mpfr_cmp(rho, eta_successful) >= 0) {
            printf("Successful\n");
        } else {
            printf("Unsuccessful\n");
        }

        // Update Radius
        update_radius(radius, rho, eta_very_successful, increase_max,
                s_norm, g_hat, H_hat, tmp);

        //if (mpfr_cmp(rho, eta_very_successful) >= 0) {
        //    //mpfr_mul(radius, radius, increase_max, MPFR_RNDN);
        //    printf("Very Successful\n");
        //} else if (mpfr_cmp(rho, eta_successful) >= 0) {
        //    // same radius
        //    printf("Successful\n");
        //} else {
        //    // radius = radius / 32
        //    mpfr_div_2ui(radius, radius, 10u, MPFR_RNDN);
        //    printf("Unsuccessful\n");
        //}
        {
            printf("\nRadius:\n"), mpfr_printf("% Re\n", radius);
        }

        //break;
    }

    tmp_pop(tmp, u);
    tmp_pop(tmp, rho);
    tmp_pop(tmp, H_hat);
    tmp_pop(tmp, g_hat);
    tmp_pop(tmp, s_norm);

    tmp_pop(tmp, cond_max);
    tmp_pop(tmp, increase_max);
    tmp_pop(tmp, eta_very_successful);
    tmp_pop(tmp, eta_successful);
    tmp_pop(tmp, radius);

    vec_clear(z, n);
    vec_clear(s, n);
    vec_clear(b, n);
    vec_clear(d, n);
    //vec_clear(g, n);

    hydu_vec_clear(a, n);
    vec_clear(zeros, n);

    mat_clear(H, n);
    vec_clear(g, n);
    tmp_pop(tmp, f);

    mat_view_clear(Q_view);
    mat_clear(Q, n);
}
