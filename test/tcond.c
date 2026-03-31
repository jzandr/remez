#include "impl.h"

void test_cond(unsigned long n, unsigned long sweeps) {
    mpfr_prec_t prec = 200;

    mpfr_t *A = mat_init(n, prec);
    mat_sym_hilbert(A, n);
    //mat_sym_arange(A, n);
    //mpfr_set_ui(A[0][n-1], n*n, MPFR_RNDN);

    mpfr_t *Q = mat_init(n, prec);
    mat_eye(Q, n);

    //mpfr_t tmp_array[TMP_COUNT];
    //for (int i = 0; i < TMP_COUNT; i++) {
    //    mpfr_init2(tmp_array[i], 2*prec);
    //}
    //unsigned long m = TMP_COUNT;
    //mpfr_t *tmp = tmp_array;
    tmp_t tmp;
    tmp_init(tmp, 16, 2*prec);

    printf("Before:\n");
    printf("A:\n");
    mat_dump(A, n); //_T
    printf("Q:\n");
    mat_dump(Q, n);
    printf("\n");

    printf("%ld Jacobi sweeps\n\n", sweeps);
    for (unsigned long i = 0; i < sweeps; i++) {
        //jacobi_sweep_cyclic(A, Q, NULL, n, tmp);
        //jacobi_sweep_maximum(A, Q, NULL, n, tmp);
        jacobi_sweep_balanced(A, Q, NULL, n, tmp);
    }

    bunch(A, Q, NULL, n, tmp);

    printf("After:\n");
    printf("A:\n");
    mat_dump(A, n); //_T
    printf("Q:\n");
    mat_dump(Q, n);
    printf("\n");

    //mat_save_as_col("out/A.npy", A, n);
    //mat_save_as_row("out/Q.npy", Q, n);

    if (true) {
        mpfr_ptr *x = vec_init(n, prec);
        mpfr_ptr *y = vec_init(n, prec);
        mpfr_ptr *z = vec_init(n, 2*prec);
        //vec_init(x, n, prec);
        //vec_init(y, n, prec);
        //vec_init(z, n, 2*prec);

        for (unsigned long i = 0; i < n; i++) {
            mpfr_set_ui(x[i], 1u, MPFR_RNDN);
        }

        printf("x:\n");
        vec_dump(x, n);

        solve(y, A, Q, x, z, n);

        printf("y:\n");
        vec_dump(y, n);

        apply(x, A, Q, y, z, n);

        printf("x:\n");
        vec_dump(x, n);

        vec_clear(x, n);
        vec_clear(y, n);
        vec_clear(z, n);
        //vec_free(x);
        //vec_free(y);
        //vec_free(z);
    }

    {

        mpfr_ptr norm_1_R = tmp_push(tmp, prec);
        mpfr_ptr norm_2_R = tmp_push(tmp, prec);
        mpfr_ptr norm_inf_R = tmp_push(tmp, prec);
        mpfr_ptr norm_1_R_inv = tmp_push(tmp, prec);
        mpfr_ptr norm_2_R_inv = tmp_push(tmp, prec);
        mpfr_ptr norm_inf_R_inv = tmp_push(tmp, prec);
        mpfr_ptr cond_1_R = tmp_push(tmp, prec);
        mpfr_ptr cond_2_R = tmp_push(tmp, prec);
        mpfr_ptr cond_inf_R = tmp_push(tmp, prec);

        //mpfr_t norm_1_R;
        //mpfr_t norm_2_R;
        //mpfr_t norm_inf_R;
        //mpfr_t norm_1_R_inv;
        //mpfr_t norm_2_R_inv;
        //mpfr_t norm_inf_R_inv;
        //mpfr_t cond_1_R;
        //mpfr_t cond_2_R;
        //mpfr_t cond_inf_R;
        //mpfr_inits2(prec, norm_1_R, norm_2_R, norm_inf_R, (mpfr_ptr) NULL);
        //mpfr_inits2(prec, norm_1_R_inv, norm_2_R_inv, norm_inf_R_inv, (mpfr_ptr) NULL);
        //mpfr_inits2(prec, cond_1_R, cond_2_R, cond_inf_R, (mpfr_ptr) NULL);

        //mpfr_ptr u = cond_2_R;

        //mpfr_ptr *x = vec_init(n, prec);
        mpfr_ptr *y = vec_init(n, prec);
        mpfr_ptr *z = vec_init(n, 2*prec);
        //vec_init(x, n, prec);
        //vec_init(y, n, prec);
        //vec_init(z, n, 2*prec);

        //printf("Call 1\n");
        norm_1_R_sub_I(norm_1_R, A, y, n, tmp);
        //printf("Call 2\n");
        norm_2_R_sub_I(norm_2_R, A, y, n, tmp);
        //printf("Call 3\n");
        norm_inf_R_sub_I(norm_inf_R, A, y, n, tmp);
        //printf("Call 4\n");
        norm_1_R_inv_sub_I(norm_1_R_inv, A, y, z, n);
        //printf("Call 5\n");
        norm_2_R_inv_sub_I(norm_2_R_inv, A, y, z, n, tmp);
        //printf("Call 6\n");
        norm_inf_R_inv_sub_I(norm_inf_R_inv, A, y, z, n);
        //printf("Call 7\n");
        cond_1_R_sub_1(cond_1_R, A, y, z, n, tmp);
        //printf("Call 8\n");
        cond_2_R_sub_1(cond_2_R, A, y, z, n, tmp);
        //printf("Call 9\n");
        cond_inf_R_sub_1(cond_inf_R, A, y, z, n, tmp);

        printf("\n");
        mpfr_printf("norm_1(R-I)       <= %Re\n", norm_1_R);
        mpfr_printf("norm_2(R-I)       <= %Re\n", norm_2_R);
        mpfr_printf("norm_inf(R-I)     <= %Re\n", norm_inf_R);
        printf("\n");
        mpfr_printf("norm_1(R^inv-I)   <= %Re\n", norm_1_R_inv);
        mpfr_printf("norm_2(R^inv-I)   <= %Re\n", norm_2_R_inv);
        mpfr_printf("norm_inf(R^inv-I) <= %Re\n", norm_inf_R_inv);
        printf("\n");
        mpfr_printf("cond_1(R)-1       <= %Re\n", cond_1_R);
        mpfr_printf("cond_2(R)-1       <= %Re\n", cond_2_R);
        mpfr_printf("cond_inf(R)-1     <= %Re\n", cond_inf_R);
        printf("\n");

        //vec_clear(x, n);
        vec_clear(y, n);
        vec_clear(z, n);
        //vec_free(x);
        //vec_free(y);
        //vec_free(z);

        tmp_pop(tmp, cond_inf_R);
        tmp_pop(tmp, cond_2_R);
        tmp_pop(tmp, cond_1_R);
        tmp_pop(tmp, norm_inf_R_inv);
        tmp_pop(tmp, norm_2_R_inv);
        tmp_pop(tmp, norm_1_R_inv);
        tmp_pop(tmp, norm_inf_R);
        tmp_pop(tmp, norm_2_R);
        tmp_pop(tmp, norm_1_R);

        //mpfr_clears(norm_1_R, norm_2_R, norm_inf_R, (mpfr_ptr) NULL);
        //mpfr_clears(norm_1_R_inv, norm_2_R_inv, norm_inf_R_inv, (mpfr_ptr) NULL);
        //mpfr_clears(cond_1_R, cond_2_R, cond_inf_R, (mpfr_ptr) NULL);
    }

    //for (int i = 0; i < TMP_COUNT; i++) {
    //    mpfr_clear(tmp_array[i]);
    //}
    tmp_clear(tmp);

    mat_clear(A, n);
    mat_clear(Q, n);
}

int main(void) {
    unsigned long n = 10;
    unsigned long sweeps = 3;
    test_cond(n, sweeps);
}
