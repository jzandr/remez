#include "impl.h"

void hydu_vec_init(hydu_vec_ptr v, unsigned long n, mpfr_prec_t prec) {
    v->_0 = vec_init(n, prec);
    v->_1 = vec_init(n, prec);
    v->_2 = vec_init(n, prec);
    v->_3 = vec_init(n, prec);
}

void hydu_vec_clear(hydu_vec_ptr v, unsigned long n) {
    vec_clear(v->_0, n);
    vec_clear(v->_1, n);
    vec_clear(v->_2, n);
    vec_clear(v->_3, n);
}

void hydu_vec_dump(hydu_vec_ptr v, unsigned long n) {
    printf("0: "), vec_dump(v->_0, n);
    printf("1: "), vec_dump(v->_1, n);
    printf("2: "), vec_dump(v->_2, n);
    printf("3: "), vec_dump(v->_3, n);
}

#undef hydu_vec_alias
void hydu_vec_alias(hydu_vec_ptr v,
        mpfr_ptr *x0, mpfr_ptr *x1, mpfr_ptr *x2, mpfr_ptr *x3)
{
    v->_0 = x0;
    v->_1 = x1;
    v->_2 = x2;
    v->_3 = x3;
}

#undef hydu_vec_at
void hydu_vec_at(hydu_ptr c, hydu_vec_ptr v, unsigned long i) {
    c->_0 = v->_0[i];
    c->_1 = v->_1[i];
    c->_2 = v->_2[i];
    c->_3 = v->_3[i];
}

void hydu_sum(hydu_ptr c, hydu_vec_ptr v, unsigned long n) {
    mpfr_sum(c->_0, v->_0, n, MPFR_RNDN);
    mpfr_sum(c->_1, v->_1, n, MPFR_RNDN);
    mpfr_sum(c->_2, v->_2, n, MPFR_RNDN);
    mpfr_sum(c->_3, v->_3, n, MPFR_RNDN);
}
