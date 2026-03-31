#include "impl.h"

// sin(i/n * pi/2) for 0<=i<=n
void chebyshev_nodes_half(mpfr_ptr *x, unsigned long n) {
    MPFR_DECL_INIT(arg, 64);
    int inex;
    for (unsigned long i = 0; i <= n; i++) {
        inex = mpfr_set_ui(arg, i, MPFR_RNDN), assert(inex == 0);
        mpfr_sinu(x[i], arg, 4*n, MPFR_RNDN);
    }
}
