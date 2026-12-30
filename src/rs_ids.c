#include <R.h>
#include <Rinternals.h>
#include <Rversion.h>

/* charIsASCII() was added to R's public C API in R 4.5.0; fall back to a
 * conservative byte scan on R 4.1-4.4 so Depends: R (>= 4.1) holds cleanly. */
static inline int mss_char_is_ascii(SEXP s)
{
#if defined(R_VERSION) && R_VERSION >= R_Version(4, 5, 0)
    return charIsASCII(s);
#else
    if (getCharCE(s) == CE_BYTES) return 0;
    int len = LENGTH(s);
    const unsigned char *c = (const unsigned char *) CHAR(s);
    for (int j = 0; j < len; j++) {
        if (c[j] >= 0x80) return 0;
    }
    return 1;
#endif
}

/* The number in each SNP id from its third character on, read in one pass
 * over the strings, for the shapes whose answer is certain without R's
 * parser: the first two bytes are ASCII (so the third character is the
 * third byte in every encoding R uses) and the rest is 1 to 15 decimal
 * digits. 15 digits stay below 2^53, so the double is the exact value, the
 * one as.numeric() gives for the same digits.
 *
 * need_rs TRUE: the first two characters must also be "rs".
 *
 * Returns a double vector with NA_REAL for every element of another shape
 * (NA, too short or too long, a sign, a space, an exponent, a non-ASCII
 * prefix, bytes-encoded): the caller decides those the old way. */
SEXP C_rs_tail_number(SEXP x, SEXP need_rs)
{
    if (TYPEOF(x) != STRSXP) error("x must be a character vector");
    int rs = asLogical(need_rs) == TRUE;
    R_xlen_t n = XLENGTH(x);
    SEXP out = PROTECT(allocVector(REALSXP, n));
    double *v = REAL(out);
    for (R_xlen_t i = 0; i < n; i++) {
        SEXP s = STRING_ELT(x, i);
        v[i] = NA_REAL;
        if (s == NA_STRING || getCharCE(s) == CE_BYTES) continue;
        int len = LENGTH(s);
        const unsigned char *c = (const unsigned char *) CHAR(s);
        int nd = len - 2;
        if (nd < 1 || nd > 15 || c[0] >= 0x80 || c[1] >= 0x80) continue;
        if (rs && (c[0] != 'r' || c[1] != 's')) continue;
        long long num = 0;
        int j;
        for (j = 2; j < len; j++) {
            unsigned int d = (unsigned int) c[j] - (unsigned int) '0';
            if (d > 9) break;
            num = num * 10 + (long long) d;
        }
        if (j == len) v[i] = (double) num;
    }
    UNPROTECT(1);
    return out;
}

/* TRUE when every element of the character vector x is NA or ASCII (R's
 * own flag on each string, no scan of its bytes). Base R's regex functions
 * convert non-ASCII strings and warn on any that are not valid in their
 * encoding, which startsWith() and the plain-rsID pass above do not, so the
 * R side runs the regex itself whenever this is FALSE. */
SEXP C_all_ascii(SEXP x)
{
    if (TYPEOF(x) != STRSXP) error("x must be a character vector");
    R_xlen_t n = XLENGTH(x);
    for (R_xlen_t i = 0; i < n; i++) {
        SEXP s = STRING_ELT(x, i);
        if (s != NA_STRING && !mss_char_is_ascii(s)) return ScalarLogical(FALSE);
    }
    return ScalarLogical(TRUE);
}

/* startsWith(x, "rs") for a character vector whose strings are all ASCII,
 * NA giving FALSE, in one pass over the strings: for an ASCII string the
 * test is on its first two bytes. Returns NULL as soon as a non-NA string
 * is not ASCII (R's own flag), and the R side then runs grepl("^rs", x),
 * whose conversions and warnings on such strings the test here does not
 * reproduce. */
SEXP C_snp_starts_rs(SEXP x)
{
    if (TYPEOF(x) != STRSXP) error("x must be a character vector");
    R_xlen_t n = XLENGTH(x);
    SEXP out = PROTECT(allocVector(LGLSXP, n));
    int *v = LOGICAL(out);
    for (R_xlen_t i = 0; i < n; i++) {
        SEXP s = STRING_ELT(x, i);
        v[i] = FALSE;
        if (s == NA_STRING) continue;
        if (!mss_char_is_ascii(s)) {
            UNPROTECT(1);
            return R_NilValue;
        }
        const char *c = CHAR(s);
        v[i] = LENGTH(s) >= 2 && c[0] == 'r' && c[1] == 's';
    }
    UNPROTECT(1);
    return out;
}
