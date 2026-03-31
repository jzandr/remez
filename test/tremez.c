#include "impl.h"

void plot_rel_err(unsigned long N, mpfr_ptr *coeff, mpfr_ptr *nodes,
        unsigned long n, tmp_ptr tmp, const char *filename)
{
    MPFR_DECL_INIT(zero, 1);
    mpfr_set_zero(zero, 0);
    MPFR_DECL_INIT(one, 1);
    mpfr_set_ui(one, 1u, MPFR_RNDN);

    mpfr_ptr *zeros = vec_init(n+1, 1);
    vec_zeros(zeros, n+1);

    mpfr_ptr a = tmp_push(tmp, mpfr_get_prec(*coeff));
    mpfr_set_ui(a, 1u, MPFR_RNDN); // This is the interval [-b, b] (here b=1)
    mpfr_div_ui(a, a, N, MPFR_RNDN);

    double *table = malloc((2*N+1) * 4 * sizeof (double));
    assert(table != NULL);

    mpfr_ptr x = tmp_push(tmp, mpfr_get_prec(*coeff));
    hydu_t rk, xk;
    hydu_init(rk, mpfr_get_prec(*coeff));
    hydu_alias(xk, x, one, one, zero);

    MPFR_DECL_INIT(arg, 64);
    int inex;
    for (unsigned long i = 0; i <= N; i++) {
        //mpfr_mul_si(x, a, i, MPFR_RNDN);
        inex = mpfr_set_ui(arg, i, MPFR_RNDN), assert(inex == 0);
        mpfr_sinu(x, arg, 4*N, MPFR_RNDN);

        cont_frac_tan_rel_err(rk, xk, coeff, zeros, n, tmp);

        table[0*(2*N+1)+(N+i)] = mpfr_get_d(x, MPFR_RNDN);
        table[1*(2*N+1)+(N+i)] = mpfr_get_d(rk->_0, MPFR_RNDN);
        table[2*(2*N+1)+(N+i)] = mpfr_get_d(rk->_1, MPFR_RNDN);
        table[3*(2*N+1)+(N+i)] = mpfr_get_d(rk->_3, MPFR_RNDN);

        mpfr_neg(x, x, MPFR_RNDN);
        cont_frac_tan_rel_err(rk, xk, coeff, zeros, n, tmp);

        table[0*(2*N+1)+(N-i)] = mpfr_get_d(x, MPFR_RNDN);
        table[1*(2*N+1)+(N-i)] = mpfr_get_d(rk->_0, MPFR_RNDN);
        table[2*(2*N+1)+(N-i)] = mpfr_get_d(rk->_1, MPFR_RNDN);
        table[3*(2*N+1)+(N-i)] = mpfr_get_d(rk->_3, MPFR_RNDN);
    }

    (void) nodes;
    npy_save_mat_as_col(filename, table, 2*N+1, 4);
 
    hydu_clear(rk);
    tmp_pop(tmp, x);
    free(table);
    tmp_pop(tmp, a);
    vec_clear(zeros, n+1);
}

void test_remez(unsigned long n, unsigned long maxiter, const char *filename,
        unsigned long N, const char *rel_err_filename)
{
    mpfr_prec_t prec = 1000;
    mpfr_ptr *coeff = vec_init(n, prec);
    mpfr_ptr *nodes = vec_init(n+1, prec);
    tmp_t tmp;
    tmp_init(tmp, 64, 2*prec);
    remez_opts_t opts;
    remez_opts_init_default(opts);
    logging_t logging;
    logging_init(logging, maxiter);

    remez(coeff, nodes, n, tmp, opts, maxiter, logging);
    plot_rel_err(N, coeff, nodes, n, tmp, rel_err_filename);
    printf("Coeff:\n");
    mpfr_ptr u = tmp_push(tmp, prec);
    mpfr_add_ui(u, coeff[0], 1, MPFR_RNDN);
    mpfr_printf("c_0: % .30Re % .8Re\n", u, coeff[0]);
    for (unsigned long i = 1; i < n; i++) {
        mpfr_sub_ui(u, coeff[i], 2*i+1, MPFR_RNDN);
        mpfr_printf("c_%ld: % .30Re % .8Re\n", i, coeff[i], u);
    }
    tmp_pop(tmp, u);

    logging_save(logging, filename);
    logging_clear(logging);
    remez_opts_clear(opts);
    tmp_clear(tmp);
    vec_clear(nodes, n+1);
    vec_clear(coeff, n);
}

int main(void) {
    unsigned long n = 9;
    unsigned long maxiter = 160;
    const char *filename = "log_tan_9.npy";
    unsigned long N = 360;
    const char *rel_err_filename = "rel_err_tan_9.npy";
    test_remez(n, maxiter, filename, N, rel_err_filename);
}
