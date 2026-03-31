#ifndef REMEZ_H
#define REMEZ_H

#include <mpfr.h>

/**** tmp.c - Stack of temporary mpfr numbers ****/

typedef struct {
    mpfr_t *stack;
    unsigned long capacity;
    unsigned long index;
} tmp_struct;
typedef tmp_struct tmp_t[1];
typedef tmp_struct *tmp_ptr;

void tmp_init(tmp_ptr tmp, unsigned long capacity, mpfr_prec_t prec);
void tmp_clear(tmp_ptr tmp);
mpfr_ptr tmp_push(tmp_ptr tmp, mpfr_prec_t prec);
void tmp_pop(tmp_ptr tmp, mpfr_ptr x);

// Macro versions
/*
#define tmp_push(tmp, prec) \
    (assert((tmp)->index < (tmp)->capacity), \
     mpfr_set_prec((tmp)->stack[(tmp)->index], (prec)), \
     (tmp)->stack[(tmp)->index++])

#define tmp_pop(tmp, x) \
    (assert((tmp)->index > 0), (tmp)->index--, \
     assert((tmp)->stack[(tmp)->index] == (x)))
*/

/**** rotate.c - Diagonalize 2x2 matrices ****/

void eigen_2x2(mpfr_ptr a, mpfr_ptr b, mpfr_ptr d, mpfr_ptr s, mpfr_ptr p,
        mpfr_ptr t);
void rotate_2x2(mpfr_ptr x, mpfr_ptr y, mpfr_srcptr s, mpfr_srcptr p,
        mpfr_ptr u, mpfr_ptr v);

/**** jacobi.c - Jacobi eigenvalue algorithm ****/

void jacobi_sweep_cyclic(mpfr_t *A, mpfr_t *Q, mpfr_ptr *g, unsigned long n,
        tmp_ptr tmp);
void jacobi_sweep_maximum(mpfr_t *A, mpfr_t *Q, mpfr_ptr *g, unsigned long n,
        tmp_ptr tmp);
void jacobi_sweep_balanced(mpfr_t *A, mpfr_t *Q, mpfr_ptr *g, unsigned long n,
        tmp_ptr tmp);

/**** bunch.c - Bunch's symmetric indefinite factorization ****/

void bunch(mpfr_t *A, mpfr_t *Q, mpfr_ptr *g, unsigned long n, tmp_ptr tmp);

/**** npy.c - Save in numpy's .npy format ****/

void npy_save_vec(const char *filename, const double *a, unsigned long len);
void npy_save_mat_as_row(const char *filename, const double *a,
        unsigned long rows, unsigned long cols);
void npy_save_mat_as_col(const char *filename, const double *a,
        unsigned long rows, unsigned long cols);

/**** matrix.c - Matrix of mpfr numbers ****/

mpfr_t *mat_init(unsigned long n, mpfr_prec_t prec);
void mat_clear(mpfr_t *A, unsigned long n);
mpfr_ptr **mat_view_init(mpfr_t *A, unsigned long n);
void mat_view_clear(mpfr_ptr **view);
void mat_set_prec(mpfr_t *A, unsigned long n, mpfr_prec_t prec);
void mat_prec_round(mpfr_t *A, unsigned long n, mpfr_prec_t prec);
void mat_eye(mpfr_t *A, unsigned long n);
void mat_dump(const mpfr_t *A, unsigned long n);
void mat_dump_T(const mpfr_t *A, unsigned long n);
void mat_get_d(const mpfr_t *A, double *a, unsigned long n);
void mat_set_d(mpfr_t *A, const double *a, unsigned long n);
void mat_save_as_row(const char *filename, const mpfr_t *A, unsigned long n);
void mat_save_as_col(const char *filename, const mpfr_t *A, unsigned long n);
void mat_sym_hilbert(mpfr_t *A, unsigned long n);
void mat_sym_arange(mpfr_t *A, unsigned long n);

/**** vector.c - Vector of mpfr numbers ****/

mpfr_ptr *vec_init(unsigned long n, mpfr_prec_t prec);
void vec_clear(mpfr_ptr *x, unsigned long n);
void vec_zeros(mpfr_ptr *x, unsigned long n);
void vec_set_prec(mpfr_ptr *x, unsigned long n, mpfr_prec_t prec);
void vec_prec_round(mpfr_ptr *x, unsigned long n, mpfr_prec_t prec);
void vec_dump(mpfr_ptr *x, unsigned long n);
void vec_dump_T(mpfr_ptr *x, unsigned long n);
void vec_get_d(mpfr_ptr *x, unsigned long n, double *a);
void vec_set_d(mpfr_ptr *x, unsigned long n, const double *a);
void vec_save(const char *filename, mpfr_ptr *x, unsigned long n);

/**** solve.c - Solve factorized linear systems of equations ****/

void Q_dot(mpfr_ptr *y, const mpfr_t *Q, const mpfr_ptr *x,
        mpfr_ptr *z, unsigned long n);
void Q_T_dot(mpfr_ptr *y, const mpfr_t *Q, const mpfr_ptr *x,
        mpfr_ptr *z, unsigned long n);
#define Q_inv_dot Q_T_dot
#define Q_T_inv_dot Q_dot
void D_dot(mpfr_ptr *y, const mpfr_t *A, const mpfr_ptr *x,
        unsigned long n);
void D_inv_dot(mpfr_ptr *y, const mpfr_t *A, const mpfr_ptr *x,
        unsigned long n);
void R_dot(mpfr_ptr *y, const mpfr_t *A, const mpfr_ptr *x,
        mpfr_ptr *z, unsigned long n);
void R_T_dot(mpfr_ptr *y, const mpfr_t *A, const mpfr_ptr *x,
        mpfr_ptr *z, unsigned long n);
void R_inv_dot(mpfr_ptr *y, const mpfr_t *A, const mpfr_ptr *x,
        mpfr_ptr *z, unsigned long n);
void R_T_inv_dot(mpfr_ptr *y, const mpfr_t *A, const mpfr_ptr *x,
        mpfr_ptr *z, unsigned long n);
void apply(mpfr_ptr *y, const mpfr_t *A, const mpfr_t *Q, mpfr_ptr *x,
        mpfr_ptr *z, unsigned long n);
void solve(mpfr_ptr *y, const mpfr_t *A, const mpfr_t *Q, mpfr_ptr *x,
        mpfr_ptr *z, unsigned long n);

/**** cond.c - Upper bounds for matrix norms and condition numbers ****/

void norm_inf_R_sub_I(mpfr_ptr norm, const mpfr_t *A, mpfr_ptr *y,
        unsigned long n, tmp_ptr tmp);
void norm_1_R_sub_I(mpfr_ptr norm, const mpfr_t *A, mpfr_ptr *y,
        unsigned long n, tmp_ptr tmp);
void norm_2_R_sub_I(mpfr_ptr norm, const mpfr_t *A, mpfr_ptr *y,
        unsigned long n, tmp_ptr tmp);
void norm_inf_R_inv_sub_I(mpfr_ptr norm, const mpfr_t *A, mpfr_ptr *y,
        mpfr_ptr *z, unsigned long n);
void norm_1_R_inv_sub_I(mpfr_ptr norm, const mpfr_t *A, mpfr_ptr *y,
        mpfr_ptr *z, unsigned long n);
void norm_2_R_inv_sub_I(mpfr_ptr norm, const mpfr_t *A, mpfr_ptr *y,
        mpfr_ptr *z, unsigned long n, tmp_ptr tmp);
void cond_inf_R_sub_1(mpfr_ptr cond, const mpfr_t *A, mpfr_ptr *y,
        mpfr_ptr *z, unsigned long n, tmp_ptr tmp);
void cond_1_R_sub_1(mpfr_ptr cond, const mpfr_t *A, mpfr_ptr *y,
        mpfr_ptr *z, unsigned long n, tmp_ptr tmp);
void cond_2_R_sub_1(mpfr_ptr cond, const mpfr_t *A, mpfr_ptr *y,
        mpfr_ptr *z, unsigned long n, tmp_ptr tmp);

/**** diagonal.c - Solve the diagonal trust region problem ****/

unsigned long diagonal_problem(mpfr_ptr *s, mpfr_ptr *d, mpfr_ptr *g, mpfr_ptr *z,
        unsigned long n, mpfr_srcptr radius, unsigned long maxiter, tmp_ptr tmp);

/**** hydu.c - Hyper dual numbers used for automatic differentiation ****/

typedef struct {
    mpfr_ptr _0;
    mpfr_ptr _1;
    mpfr_ptr _2;
    mpfr_ptr _3;
} hydu_struct;
typedef hydu_struct hydu_t[1];
typedef hydu_struct *hydu_ptr;

void hydu_init(hydu_ptr c, mpfr_prec_t prec);
void hydu_clear(hydu_ptr c);
mpfr_prec_t hydu_get_prec(const hydu_ptr a);
void hydu_alias(hydu_ptr c, mpfr_ptr a0, mpfr_ptr a1, mpfr_ptr a2, mpfr_ptr a3);
void hydu_tmp_push(hydu_ptr c, tmp_ptr tmp, mpfr_prec_t prec);
void hydu_tmp_pop(tmp_ptr tmp, hydu_ptr c);
void hydu_set_zero(hydu_ptr c);
void hydu_set_d(hydu_ptr c, double a0, double a1, double a2, double a3);
void hydu_dump(const hydu_ptr a);
void hydu_neg(hydu_ptr c, const hydu_ptr a);
void hydu_add(hydu_ptr c, const hydu_ptr a, const hydu_ptr b);
void hydu_sub(hydu_ptr c, const hydu_ptr a, const hydu_ptr b);
void hydu_add_ui(hydu_ptr c, const hydu_ptr a, unsigned long b);
void hydu_sub_ui(hydu_ptr c, const hydu_ptr a, unsigned long b);
void hydu_mul_ui(hydu_ptr c, const hydu_ptr a, unsigned long b);
void hydu_mul_2ui(hydu_ptr c, const hydu_ptr a, unsigned long b);
void hydu_div_ui(hydu_ptr c, const hydu_ptr a, unsigned long b);
void hydu_div_2ui(hydu_ptr c, const hydu_ptr a, unsigned long b);
void hydu_sqr(hydu_ptr c, const hydu_ptr a, tmp_ptr tmp);
void hydu_mul(hydu_ptr c, const hydu_ptr a, const hydu_ptr b, tmp_ptr tmp);
void hydu_div(hydu_ptr c, const hydu_ptr a, const hydu_ptr b, tmp_ptr tmp);
void hydu_sqrt(hydu_ptr c, const hydu_ptr a, tmp_ptr tmp);

// Macro version
/*
#define hydu_get_prec(a) \
    (assert(mpfr_get_prec((a)->_1) <= mpfr_get_prec((a)->_0)), \
     assert(mpfr_get_prec((a)->_2) <= mpfr_get_prec((a)->_0)), \
     assert(mpfr_get_prec((a)->_3) <= mpfr_get_prec((a)->_0)), \
     mpfr_get_prec((a)->_0))

#define hydu_alias(c, a0, a1, a2, a3) \
    ((c)->_0 = (a0), (c)->_1 = (a1), (c)->_2 = (a2), (c)->_3 = (a3))

#define hydu_tmp_push(c, tmp, prec) \
    ((c)->_0 = tmp_push((tmp), (prec)), (c)->_1 = tmp_push((tmp), (prec)), \
     (c)->_2 = tmp_push((tmp), (prec)), (c)->_3 = tmp_push((tmp), (prec)))

#define hydu_tmp_pop(tmp, c) \
    (tmp_pop((tmp), (c)->_3), tmp_pop((tmp), (c)->_2), \
     tmp_pop((tmp), (c)->_1), tmp_pop((tmp), (c)->_0))
*/

/**** hydu_tan.c - Hyper dual tangent ****/

void hydu_tan(hydu_ptr z, const hydu_ptr x, tmp_ptr tmp);
void hydu_tan_tail(hydu_ptr z, const hydu_ptr x, tmp_ptr tmp);

/**** hydu_vec.c - Vector of Hyper dual numbers ****/

typedef struct {
    mpfr_ptr *_0;
    mpfr_ptr *_1;
    mpfr_ptr *_2;
    mpfr_ptr *_3;
} hydu_vec_struct;
typedef hydu_vec_struct hydu_vec_t[1];
typedef hydu_vec_struct *hydu_vec_ptr;

void hydu_vec_init(hydu_vec_ptr v, unsigned long n, mpfr_prec_t prec);
void hydu_vec_clear(hydu_vec_ptr v, unsigned long n);
void hydu_vec_dump(hydu_vec_ptr v, unsigned long n);
void hydu_vec_alias(hydu_vec_ptr v, mpfr_ptr *x0, mpfr_ptr *x1,
        mpfr_ptr *x2, mpfr_ptr *x3);
void hydu_vec_at(hydu_ptr c, hydu_vec_ptr v, unsigned long i);
void hydu_sum(hydu_ptr c, hydu_vec_ptr v, unsigned long n);

// Macro version
/*
#define hydu_vec_alias(v, x0, x1, x2, x3) \
    ((v)->_0 = (x0), (v)->_1 = (x1), (v)->_2 = (x2), (v)->_3 = (x3))

#define hydu_vec_at(c, v, i) \
    ((c)->_0 = (v)->_0[(i)], (c)->_1 = (v)->_1[(i)], \
     (c)->_2 = (v)->_2[(i)], (c)->_3 = (v)->_3[(i)])
*/

/**** model_tan.c - Cost function for continued fraction of tan ****/

typedef struct {
    mpfr_ptr *nodes;
    mpfr_ptr *zeros;
    hydu_vec_t target;
    hydu_vec_t residual;
} args_tan_struct;
typedef args_tan_struct args_tan_t[1];
typedef args_tan_struct *args_tan_ptr;

void args_tan_init(args_tan_ptr args, unsigned long n, mpfr_prec_t prec);
void args_tan_clear(args_tan_ptr args, unsigned long n);
void cont_frac_tan_rel_err(hydu_ptr w, const hydu_ptr x,
        mpfr_ptr *const c, mpfr_ptr *const zeros, unsigned long n, tmp_t tmp);
void hess_tan(mpfr_ptr f, mpfr_ptr *g, mpfr_t *H,
        mpfr_ptr *const x, mpfr_ptr **const Q_view,
        unsigned long n, void *args_void, tmp_ptr tmp);
void func_tan(mpfr_ptr f, mpfr_ptr *const x,
        unsigned long n, void *args_void, tmp_ptr tmp);
void residuals_tan(mpfr_ptr *const coeff, unsigned long n,
        args_tan_ptr args, tmp_ptr tmp);

/**** rosenbrock.c - Test trust region method ****/

void trust_region_rosen(mpfr_ptr *x, unsigned long n, tmp_ptr tmp);

/**** cost_rosenbrock.c - Cost Function: Rosenbrock ****/

typedef struct {
    mpfr_ptr *zeros;
    hydu_vec_t a;
} args_rosenbrock_struct;
typedef args_rosenbrock_struct args_rosenbrock_t[1];
typedef args_rosenbrock_struct *args_rosenbrock_ptr;

void args_rosenbrock_init(args_rosenbrock_ptr args, unsigned long n,
        mpfr_prec_t prec);
void args_rosenbrock_clear(args_rosenbrock_ptr args, unsigned long n);
void hess_rosenbrock(mpfr_ptr f, mpfr_ptr *g, mpfr_t *H,
        mpfr_ptr *const x, mpfr_ptr **const Q_view,
        unsigned long n, void *args_void, tmp_ptr tmp);
void func_rosenbrock(mpfr_ptr f, mpfr_ptr *const x,
        unsigned long n, void *args, tmp_ptr tmp);

/**** logging.c - Log data ****/

typedef struct {
    unsigned long step;
    unsigned long steps_max;
    double *residual_min;
    double *residual_max;
    double *radius;
    double *rho;
    unsigned long *inner_iter;
    unsigned long *nodes_updated;
    double *variance;
    double *cond_R;
    double *cond_D;
} logging_struct;
typedef logging_struct logging_t[1];
typedef logging_struct *logging_ptr;

void logging_init(logging_ptr logging, unsigned long n);
void logging_clear(logging_ptr logging);
void logging_save(logging_ptr logging, const char *filename);

/**** trust.c - Trust region method ****/

typedef struct {
    unsigned long maxiter_outer;
    unsigned long maxiter_inner;
    mpfr_t eta_successful;
    mpfr_t eta_very_successful;
    mpfr_t increase_max;
    mpfr_t cond_max;
} tr_opts_struct;
typedef tr_opts_struct tr_opts_t[1];
typedef tr_opts_struct *tr_opts_ptr;
typedef tr_opts_struct const *tr_opts_srcptr;

typedef struct {
    mpfr_t radius;
    mpfr_t *Q;
    mpfr_ptr **Q_view;
    mpfr_t f;
    mpfr_ptr *g;
    mpfr_t *H;
    mpfr_ptr *b;
    mpfr_ptr *d;
    mpfr_ptr *s;
    mpfr_ptr *z;
} tr_work_struct;
typedef tr_work_struct tr_work_t[1];
typedef tr_work_struct *tr_work_ptr;

void tr_opts_init_default(tr_opts_ptr opts, unsigned long n, mpfr_prec_t prec);
void tr_opts_clear(tr_opts_ptr opts);
void tr_work_init_default(tr_work_ptr work, unsigned long n, mpfr_prec_t prec);
void tr_work_clear(tr_work_ptr work, unsigned long n);

typedef void (*hess_ptr)(mpfr_ptr f, mpfr_ptr *g, mpfr_t *H,
        mpfr_ptr *const x, mpfr_ptr **const Q_view,
        unsigned long n, void *args, tmp_ptr tmp);

typedef void (*func_ptr)(mpfr_ptr f, 
        mpfr_ptr *const x,
        unsigned long n, void *args, tmp_ptr tmp);

bool trust_region_step(hess_ptr hess, func_ptr func, void *args,
        mpfr_ptr *x, unsigned long n, tr_opts_srcptr opts,
        tr_work_ptr work, tmp_ptr tmp, logging_ptr logging);

/**** chebyshev.c - Chebyshev nodes ****/

void chebyshev_nodes_half(mpfr_ptr *x, unsigned long n);

/**** remez.c - Remez algorithm ****/

typedef struct {
    mpfr_t alpha;
    mpfr_t beta;
} remez_opts_struct;
typedef remez_opts_struct remez_opts_t[1];
typedef remez_opts_struct *remez_opts_ptr;
typedef remez_opts_struct const *remez_opts_srcptr;

void remez_opts_init_default(remez_opts_ptr opts);
void remez_opts_clear(remez_opts_ptr opts);
void remez(mpfr_ptr *coeff, mpfr_ptr *nodes, unsigned long n, tmp_ptr tmp,
        remez_opts_srcptr ropts, unsigned long maxiter, logging_ptr logging);

#endif /* REMEZ_H */
