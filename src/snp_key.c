#include <R.h>
#include <Rinternals.h>

/* A numeric sort key for rsIDs, in the byte order of the strings.
 *
 * For every element of the form "rs" followed by 1 to 14 decimal digits
 * the key is the digits read as a number left-aligned to 14 places (that
 * is, padded on the right with zeros) times 16, plus the number of digits.
 * Two ids have the same key exactly when they are the same string, and
 * keys compare as the strings do byte by byte (C locale): a longer digit
 * run that extends a shorter one sorts after it, and otherwise the first
 * differing digit decides. Keys stay below 1.6e15, so a double holds each
 * one exactly.
 *
 * Returns NULL when any element is NA or has another shape. */
SEXP C_snp_sort_key(SEXP x)
{
    if (TYPEOF(x) != STRSXP) return R_NilValue;
    R_xlen_t n = XLENGTH(x);
    SEXP out = PROTECT(allocVector(REALSXP, n));
    double *k = REAL(out);
    static const double pow10[15] = {
        1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7,
        1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14
    };
    for (R_xlen_t i = 0; i < n; i++) {
        SEXP s = STRING_ELT(x, i);
        if (s == NA_STRING) { UNPROTECT(1); return R_NilValue; }
        int len = LENGTH(s);
        const char *c = CHAR(s);
        int nd = len - 2;
        if (nd < 1 || nd > 14 || c[0] != 'r' || c[1] != 's') {
            UNPROTECT(1);
            return R_NilValue;
        }
        long long v = 0;
        for (int j = 2; j < len; j++) {
            unsigned char d = (unsigned char) c[j] - (unsigned char) '0';
            if (d > 9) { UNPROTECT(1); return R_NilValue; }
            v = v * 10 + d;
        }
        /* v < 1e14 and the factor <= 1e13, the product < 1e14: exact */
        double padded = (double) v * pow10[14 - nd];
        k[i] = padded * 16.0 + (double) nd;
    }
    UNPROTECT(1);
    return out;
}
