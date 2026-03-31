#include "impl.h"

// The const qualifier on hydu_ptr does not actually prevent us from
// modifying the components. But it serves as documentation that we
// promise to not do so.

// The implementations must correctly handle the case when
// each of (c1,c2), (a1,a2) and (b1,b2) alias.
// That is c1==c2 && a1==a2 && b1==b2.

void hydu_init(hydu_ptr c, mpfr_prec_t prec) {
    mpfr_t *storage = malloc(4 * sizeof (mpfr_t));
    c->_0 = storage[0];
    c->_1 = storage[1];
    c->_2 = storage[2];
    c->_3 = storage[3];
    mpfr_init2(c->_0, prec);
    mpfr_init2(c->_1, prec);
    mpfr_init2(c->_2, prec);
    mpfr_init2(c->_3, prec);
}

void hydu_clear(hydu_ptr c) {
    mpfr_clear(c->_0);
    mpfr_clear(c->_1);
    mpfr_clear(c->_2);
    mpfr_clear(c->_3);
    mpfr_t *storage = (mpfr_t *) c->_0;
    free(storage);
    c->_0 = NULL;
    c->_1 = NULL;
    c->_2 = NULL;
    c->_3 = NULL;
}

#undef hydu_get_prec
mpfr_prec_t hydu_get_prec(const hydu_ptr a) {
    mpfr_prec_t prec = mpfr_get_prec(a->_0);
    assert(mpfr_get_prec(a->_1) <= prec);
    assert(mpfr_get_prec(a->_2) <= prec);
    assert(mpfr_get_prec(a->_3) <= prec);
    return prec;
}

#undef hydu_alias
void hydu_alias(hydu_ptr c, mpfr_ptr a0, mpfr_ptr a1, mpfr_ptr a2, mpfr_ptr a3) {
    c->_0 = a0;
    c->_1 = a1;
    c->_2 = a2;
    c->_3 = a3;
}

#undef hydu_tmp_push
void hydu_tmp_push(hydu_ptr c, tmp_ptr tmp, mpfr_prec_t prec) {
    c->_0 = tmp_push(tmp, prec);
    c->_1 = tmp_push(tmp, prec);
    c->_2 = tmp_push(tmp, prec);
    c->_3 = tmp_push(tmp, prec);
}

#undef hydu_tmp_pop
void hydu_tmp_pop(tmp_ptr tmp, hydu_ptr c) {
    tmp_pop(tmp, c->_3);
    tmp_pop(tmp, c->_2);
    tmp_pop(tmp, c->_1);
    tmp_pop(tmp, c->_0);
}

void hydu_set_zero(hydu_ptr c) {
    mpfr_set_zero(c->_0, 0);
    mpfr_set_zero(c->_1, 0);
    mpfr_set_zero(c->_2, 0);
    mpfr_set_zero(c->_3, 0);
}

void hydu_set_d(hydu_ptr c, double a0, double a1, double a2, double a3) {
    mpfr_set_d(c->_0, a0, MPFR_RNDN);
    mpfr_set_d(c->_1, a1, MPFR_RNDN);
    mpfr_set_d(c->_2, a2, MPFR_RNDN);
    mpfr_set_d(c->_3, a3, MPFR_RNDN);
}

void hydu_dump(const hydu_ptr a)  {
    mpfr_printf("0: % Re\n", a->_0);
    mpfr_printf("1: % Re\n", a->_1);
    mpfr_printf("2: % Re\n", a->_2);
    mpfr_printf("3: % Re\n", a->_3);
}

ATTR_HOT void hydu_neg(hydu_ptr c, const hydu_ptr a) {
    mpfr_neg(c->_0, a->_0, MPFR_RNDN);
    mpfr_neg(c->_1, a->_1, MPFR_RNDN);
    mpfr_neg(c->_2, a->_2, MPFR_RNDN);
    mpfr_neg(c->_3, a->_3, MPFR_RNDN);
}

ATTR_HOT void hydu_add(hydu_ptr c, const hydu_ptr a, const hydu_ptr b) {
    mpfr_add(c->_0, a->_0, b->_0, MPFR_RNDN);
    mpfr_add(c->_1, a->_1, b->_1, MPFR_RNDN);
    mpfr_add(c->_2, a->_2, b->_2, MPFR_RNDN);
    mpfr_add(c->_3, a->_3, b->_3, MPFR_RNDN);
}

ATTR_HOT void hydu_sub(hydu_ptr c, const hydu_ptr a, const hydu_ptr b) {
    mpfr_sub(c->_0, a->_0, b->_0, MPFR_RNDN);
    mpfr_sub(c->_1, a->_1, b->_1, MPFR_RNDN);
    mpfr_sub(c->_2, a->_2, b->_2, MPFR_RNDN);
    mpfr_sub(c->_3, a->_3, b->_3, MPFR_RNDN);
}

ATTR_HOT void hydu_add_ui(hydu_ptr c, const hydu_ptr a, unsigned long b) {
    mpfr_add_ui(c->_0, a->_0, b, MPFR_RNDN);
    mpfr_set(c->_1, a->_1, MPFR_RNDN);
    mpfr_set(c->_2, a->_2, MPFR_RNDN);
    mpfr_set(c->_3, a->_3, MPFR_RNDN);
}

ATTR_HOT void hydu_sub_ui(hydu_ptr c, const hydu_ptr a, unsigned long b) {
    mpfr_sub_ui(c->_0, a->_0, b, MPFR_RNDN);
    mpfr_set(c->_1, a->_1, MPFR_RNDN);
    mpfr_set(c->_2, a->_2, MPFR_RNDN);
    mpfr_set(c->_3, a->_3, MPFR_RNDN);
}

ATTR_HOT void hydu_mul_ui(hydu_ptr c, const hydu_ptr a, unsigned long b) {
    mpfr_mul_ui(c->_0, a->_0, b, MPFR_RNDN);
    mpfr_mul_ui(c->_1, a->_1, b, MPFR_RNDN);
    mpfr_mul_ui(c->_2, a->_2, b, MPFR_RNDN);
    mpfr_mul_ui(c->_3, a->_3, b, MPFR_RNDN);
}

ATTR_HOT void hydu_mul_2ui(hydu_ptr c, const hydu_ptr a, unsigned long b) {
    mpfr_mul_2ui(c->_0, a->_0, b, MPFR_RNDN);
    mpfr_mul_2ui(c->_1, a->_1, b, MPFR_RNDN);
    mpfr_mul_2ui(c->_2, a->_2, b, MPFR_RNDN);
    mpfr_mul_2ui(c->_3, a->_3, b, MPFR_RNDN);
}

ATTR_HOT void hydu_div_ui(hydu_ptr c, const hydu_ptr a, unsigned long b) {
    mpfr_div_ui(c->_0, a->_0, b, MPFR_RNDN);
    mpfr_div_ui(c->_1, a->_1, b, MPFR_RNDN);
    mpfr_div_ui(c->_2, a->_2, b, MPFR_RNDN);
    mpfr_div_ui(c->_3, a->_3, b, MPFR_RNDN);
}

ATTR_HOT void hydu_div_2ui(hydu_ptr c, const hydu_ptr a, unsigned long b) {
    mpfr_div_2ui(c->_0, a->_0, b, MPFR_RNDN);
    mpfr_div_2ui(c->_1, a->_1, b, MPFR_RNDN);
    mpfr_div_2ui(c->_2, a->_2, b, MPFR_RNDN);
    mpfr_div_2ui(c->_3, a->_3, b, MPFR_RNDN);
}

/*
def hydu_sqr(a):
    c0 = a[0] * a[0]
    c1 = a[0] * a[1]
    c2 = a[0] * a[2]
    c3 = a[0] * a[3] + a[1] * a[2]
    return (c0, 2*c1, 2*c2, 2*c3)
*/
ATTR_HOT void hydu_sqr(hydu_ptr c, const hydu_ptr a, tmp_ptr tmp) {
    mpfr_prec_t prec = mpfr_get_prec(a->_0);
    mpfr_ptr u = tmp_push(tmp, 2 * prec);
    mpfr_ptr v = tmp_push(tmp, 2 * prec);
    int inex;

    inex = mpfr_mul(u, a->_0, a->_3, MPFR_RNDN), assert(inex == 0);
    inex = mpfr_mul(v, a->_1, a->_2, MPFR_RNDN), assert(inex == 0);
    mpfr_add(c->_3, u, v, MPFR_RNDN);
    mpfr_mul_2ui(c->_3, c->_3, 1u, MPFR_RNDN);

    mpfr_mul(c->_2, a->_0, a->_2, MPFR_RNDN);
    inex = mpfr_mul_2ui(c->_2, c->_2, 1u, MPFR_RNDN), assert(inex == 0);

    mpfr_mul(c->_1, a->_0, a->_1, MPFR_RNDN);
    inex = mpfr_mul_2ui(c->_1, c->_1, 1u, MPFR_RNDN), assert(inex == 0);

    mpfr_sqr(c->_0, a->_0, MPFR_RNDN);

    tmp_pop(tmp, v);
    tmp_pop(tmp, u);
}

/*
def hydu_mul(a, b):
    c0 = a[0] * b[0]
    c1 = a[0] * b[1] + a[1] * b[0]
    c2 = a[0] * b[2] + a[2] * b[0]
    c3 = (a[0] * b[3] + a[3] * b[0]) + (a[1] * b[2] + a[2] * b[1])
    return (c0, c1, c2, c3)
*/
ATTR_HOT void hydu_mul(hydu_ptr c, const hydu_ptr a, const hydu_ptr b,
        tmp_ptr tmp)
{
    mpfr_prec_t prec = mpfr_get_prec(a->_0);
    assert(mpfr_get_prec(b->_0) == prec);
    mpfr_ptr u = tmp_push(tmp, 2 * prec);
    mpfr_ptr v = tmp_push(tmp, 2 * prec);
    mpfr_ptr w = tmp_push(tmp, 2 * prec);
    mpfr_ptr x = tmp_push(tmp, 2 * prec);
    int inex;

    inex = mpfr_mul(u, a->_0, b->_3, MPFR_RNDN), assert(inex == 0);
    inex = mpfr_mul(v, a->_1, b->_2, MPFR_RNDN), assert(inex == 0);
    inex = mpfr_mul(w, a->_2, b->_1, MPFR_RNDN), assert(inex == 0);
    inex = mpfr_mul(x, a->_3, b->_0, MPFR_RNDN), assert(inex == 0);
    mpfr_ptr tab[4] = {u, v, w, x};
    mpfr_sum(c->_3, tab, 4, MPFR_RNDN);

    inex = mpfr_mul(u, a->_0, b->_2, MPFR_RNDN), assert(inex == 0);
    inex = mpfr_mul(v, a->_2, b->_0, MPFR_RNDN), assert(inex == 0);
    inex = mpfr_mul(w, a->_0, b->_1, MPFR_RNDN), assert(inex == 0);
    inex = mpfr_mul(x, a->_1, b->_0, MPFR_RNDN), assert(inex == 0);
    mpfr_add(c->_2, u, v, MPFR_RNDN);
    mpfr_add(c->_1, w, x, MPFR_RNDN);

    mpfr_mul(c->_0, a->_0, b->_0, MPFR_RNDN);

    tmp_pop(tmp, x);
    tmp_pop(tmp, w);
    tmp_pop(tmp, v);
    tmp_pop(tmp, u);
}

/*
def hydu_div(a, b):
    c0 = a[0] / b[0]
    c1 = (a[1] - c0 * b[1]) / b[0]
    c2 = (a[2] - c0 * b[2]) / b[0]
    c3 = ((a[3] - c0 * b[3]) - (c1 * b[2] + c2 * b[1])) / b[0]
    return (c0, c1, c2, c3)
*/
ATTR_HOT void hydu_div(hydu_ptr c, const hydu_ptr a, const hydu_ptr b,
        tmp_ptr tmp)
{
    mpfr_prec_t prec = mpfr_get_prec(a->_0);
    assert(mpfr_get_prec(b->_0) == prec);
    mpfr_ptr c0 = tmp_push(tmp, 2 * prec);
    mpfr_ptr c1 = tmp_push(tmp, 2 * prec);
    mpfr_ptr c2 = tmp_push(tmp, 2 * prec);
    mpfr_ptr c3 = tmp_push(tmp, 2 * prec);
    mpfr_ptr d0 = tmp_push(tmp, 2 * prec);
    mpfr_ptr d1 = tmp_push(tmp, 2 * prec);
    mpfr_ptr d2 = tmp_push(tmp, 2 * prec);

    mpfr_div(c0, a->_0, b->_0, MPFR_RNDN);

    mpfr_mul(c1, c0, b->_1, MPFR_RNDN);
    mpfr_sub(c1, a->_1, c1, MPFR_RNDN);
    mpfr_div(c1, c1, b->_0, MPFR_RNDN);

    mpfr_mul(c2, c0, b->_2, MPFR_RNDN);
    mpfr_sub(c2, a->_2, c2, MPFR_RNDN);
    mpfr_div(c2, c2, b->_0, MPFR_RNDN);

    mpfr_mul(d0, c0, b->_3, MPFR_RNDN);
    mpfr_mul(d1, c1, b->_2, MPFR_RNDN);
    mpfr_mul(d2, c2, b->_1, MPFR_RNDN);
    mpfr_neg(d0, d0, MPFR_RNDN);
    mpfr_neg(d1, d1, MPFR_RNDN);
    mpfr_neg(d2, d2, MPFR_RNDN);
    mpfr_ptr tab[4] = {a->_3, d0, d1, d2};
    mpfr_sum(c3, tab, 4, MPFR_RNDN);
    mpfr_div(c->_3, c3, b->_0, MPFR_RNDN);

    mpfr_set(c->_2, c2, MPFR_RNDN);
    mpfr_set(c->_1, c1, MPFR_RNDN);
    mpfr_set(c->_0, c0, MPFR_RNDN);

    tmp_pop(tmp, d2);
    tmp_pop(tmp, d1);
    tmp_pop(tmp, d0);
    tmp_pop(tmp, c3);
    tmp_pop(tmp, c2);
    tmp_pop(tmp, c1);
    tmp_pop(tmp, c0);
}

/*
def hydu_sqrt(a):
    c0 = sqrt(a[0])
    c1 = (a[1] / 2) / c0
    c2 = (a[2] / 2) / c0
    c3 = (a[3] / 2 - c1 * c2) / c0
    return (c0, c1, c2, c3)
*/
ATTR_HOT void hydu_sqrt(hydu_ptr c, const hydu_ptr a, tmp_ptr tmp) {
    mpfr_prec_t prec = mpfr_get_prec(a->_0);
    mpfr_ptr c0 = tmp_push(tmp, 2 * prec);
    mpfr_ptr c1 = tmp_push(tmp, 2 * prec);
    mpfr_ptr c2 = tmp_push(tmp, 2 * prec);
    mpfr_ptr c3 = tmp_push(tmp, 2 * prec);
    int inex;

    mpfr_sqrt(c0, a->_0, MPFR_RNDN);
    inex = mpfr_mul_2ui(c0, c0, 1u, MPFR_RNDN), assert(inex == 0);

    mpfr_div(c1, a->_1, c0, MPFR_RNDN);

    mpfr_div(c2, a->_2, c0, MPFR_RNDN);

    mpfr_mul(c3, c1, c2, MPFR_RNDN);
    inex = mpfr_mul_2ui(c3, c3, 1u, MPFR_RNDN), assert(inex == 0);
    mpfr_sub(c3, a->_3, c3, MPFR_RNDN);
    mpfr_div(c->_3, c3, c0, MPFR_RNDN);

    mpfr_set(c->_2, c2, MPFR_RNDN);
    mpfr_set(c->_1, c1, MPFR_RNDN);
    mpfr_div_2ui(c->_0, c0, 1u, MPFR_RNDN);

    tmp_pop(tmp, c3);
    tmp_pop(tmp, c2);
    tmp_pop(tmp, c1);
    tmp_pop(tmp, c0);
}
