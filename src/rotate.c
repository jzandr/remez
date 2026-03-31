#include "impl.h"

/*
 * Decompose [a,b; b,d] = [c,s; -s,c] @ [d1,0; 0,d2] @ [c,-s; s,c]
 * i.e. A = U.T @ D @ U or D = U @ A @ U.T
 * with A = [a,b; b,d], U = [c,-s; s,c], D=[d1,0; 0,d2]
 * such that:
 * 1. c*c + s*s = 1
 * 2. abs(s) <= c
 * Under these constraints c,s are unique except for
 * abs(s) = c = sqrt(2)/2
 * which is the case when a = d.
 * This algorithm will fail if a=d and b=0,
 * which is only the case when A is a multiple of the Identity.
 * Instead of c return p = (1 - c) / s
 * This can be used like this:
 * c*X - s*Y = X - s * (Y + p * X)
 * s*X + c*Y = Y + s * (X - p * Y)
 *
 * Input: a, d, b of precsion p
 *        s, p, t should have presision 2*p
 * Output: d1 in a, d2 in d, 0 in b, s, p, t
 */
ATTR_HOT void eigen_2x2(mpfr_ptr a, mpfr_ptr b, mpfr_ptr d,
        mpfr_ptr s, mpfr_ptr p, mpfr_ptr t)
{
    assert(mpfr_get_prec(a) == mpfr_get_prec(b));
    assert(mpfr_get_prec(d) == mpfr_get_prec(b));
    assert(mpfr_get_prec(s) == mpfr_get_prec(t));
    assert(mpfr_get_prec(p) == mpfr_get_prec(t));
    assert(mpfr_get_prec(t) == 2 * mpfr_get_prec(b));

    // r = (d - a) / 2
    mpfr_ptr r = s;
    mpfr_sub(r, d, a, MPFR_RNDN);
    mpfr_div_2ui(r, r, 1u, MPFR_RNDN);

    // t = b / (r + copysign(hypot(r, b), r))
    mpfr_hypot(t, r, b, MPFR_RNDN);
    assert(mpfr_regular_p(t));
    mpfr_copysign(t, t, r, MPFR_RNDN);
    mpfr_add(t, r, t, MPFR_RNDN);
    mpfr_div(t, b, t, MPFR_RNDN);

    // e = b * t
    mpfr_ptr e = s;
    mpfr_mul(e, b, t, MPFR_RNDN);

    // d1 = a - e
    mpfr_ptr d1 = a;
    mpfr_sub(d1, a, e, MPFR_RNDN);

    // d2 = d + e
    mpfr_ptr d2 = d;
    mpfr_add(d2, d, e, MPFR_RNDN);

    // b = 0
    mpfr_set_zero(b, 0);

    // v = sqrt(1 + t * t)
    mpfr_ptr v = p;
    mpfr_sqr(v, t, MPFR_RNDN);
    mpfr_add_ui(v, v, 1u, MPFR_RNDN);
    mpfr_sqrt(v, v, MPFR_RNDN);

    // s = t / v
    mpfr_div(s, t, v, MPFR_RNDN);

    // p = t / (1 + v)
    mpfr_add_ui(p, v, 1u, MPFR_RNDN);
    mpfr_div(p, t, p, MPFR_RNDN);
}

/* x' = x - s * (y + p * x)
 * y' = y + s * (x - p * y)
 * x, y precision p
 * s, p, u, v precision 2*p
 */
ATTR_HOT void rotate_2x2(mpfr_ptr x, mpfr_ptr y,
        mpfr_srcptr s, mpfr_srcptr p,
        mpfr_ptr u, mpfr_ptr v)
{
    assert(mpfr_get_prec(x) == mpfr_get_prec(y));
    assert(mpfr_get_prec(s) == mpfr_get_prec(p));
    assert(mpfr_get_prec(u) == mpfr_get_prec(v));
    assert(mpfr_get_prec(s) == mpfr_get_prec(u));
    assert(mpfr_get_prec(s) == 2 * mpfr_get_prec(x));

    mpfr_mul(u, p, x, MPFR_RNDN);
    mpfr_mul(v, p, y, MPFR_RNDN);
    mpfr_add(u, y, u, MPFR_RNDN);
    mpfr_sub(v, x, v, MPFR_RNDN);
    mpfr_mul(u, s, u, MPFR_RNDN);
    mpfr_mul(v, s, v, MPFR_RNDN);
    mpfr_sub(x, x, u, MPFR_RNDN);
    mpfr_add(y, y, v, MPFR_RNDN);
}
