#include "impl.h"

void test_trust_rosenbrock(unsigned long n) {
    mpfr_prec_t prec = 100;
    tmp_t tmp;
    tmp_init(tmp, 64, 2 * prec);
    mpfr_ptr *x = vec_init(n, prec);

    tr_opts_t opts;
    tr_opts_init_default(opts, n, prec);
    tr_work_t work;
    tr_work_init_default(work, n, prec);

    opts->maxiter_outer = 34;

    for (unsigned long i = 0; i < n; i++) {
        mpfr_set_ui(x[i], 2u + i, MPFR_RNDN);
        if (i % 2 == 0) {
            mpfr_neg(x[i], x[i], MPFR_RNDN);
        }
    }

    args_rosenbrock_t args;
    args_rosenbrock_init(args, n, prec);

    logging_t logging;
    logging_init(logging, opts->maxiter_outer);

    //trust_region_rosen(x, n, tmp);
    //trust_region(x, n, opts, work, tmp);
    for (unsigned long iter = 0; iter < opts->maxiter_outer; iter++) {
        bool success = trust_region_step(hess_rosenbrock, func_rosenbrock,
                args, x, n, opts, work, tmp, logging);
        (void) success;
        logging->step++;
    }

    logging_clear(logging);
    args_rosenbrock_clear(args, n);

    tr_work_clear(work, n);
    tr_opts_clear(opts);
    vec_clear(x, n);
    tmp_clear(tmp);
}

void test_trust_tan(unsigned long n) {
    assert(n > 0);
    mpfr_prec_t prec = 100;
    tmp_t tmp;
    tmp_init(tmp, 64, 2 * prec);
    mpfr_ptr *coeff = vec_init(n, prec);

    tr_opts_t opts;
    tr_opts_init_default(opts, n, prec);
    tr_work_t work;
    tr_work_init_default(work, n, prec);

    opts->maxiter_outer = 10;

    mpfr_set_zero(coeff[0], 0);
    for (unsigned long i = 1; i < n; i++) {
        mpfr_set_ui(coeff[i], 2 * i + 1, MPFR_RNDN);
    }

    args_tan_t args;
    args_tan_init(args, n, prec);
    chebyshev_nodes_half(args->nodes, n);
    vec_dump(args->nodes, n+1);

    logging_t logging;
    logging_init(logging, opts->maxiter_outer);

    for (unsigned long iter = 0; iter < opts->maxiter_outer; iter++) {
        trust_region_step(hess_tan, func_tan,
                args, coeff, n, opts, work, tmp, logging);
        residuals_tan(coeff, n, args, tmp);
        vec_dump(args->residual->_0, n+1);
        logging->step++;
    }

    logging_clear(logging);
    args_tan_clear(args, n);
    tr_work_clear(work, n);
    tr_opts_clear(opts);
    vec_clear(coeff, n);
    tmp_clear(tmp);
}

int main(void) {
    unsigned long n = 2;
    test_trust_rosenbrock(n);
    //test_trust_tan(n);
}
