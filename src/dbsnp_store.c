/* The dbSNP store's reader and builder (R/dbsnp_store.R, R/prebuild_tables.R).
 *
 * A store holds flat native-endian files, one value per row of a SNPlocs
 * package's table, in its row order: positions (int32), allele codes (one
 * byte) and rsIDs (int32), plus a direct-address map from rs number to row
 * (int32, 1-based row, 0 where no row has that rs number). The reader maps a
 * file read-only and gathers the values at the requested rows. Mapping a file
 * needs POSIX mmap: on Windows every entry point stops with an error and the
 * R side never calls them there (it takes the SNPlocs path instead). */
#include <R.h>
#include <Rinternals.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

#ifndef _WIN32
#include <errno.h>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <unistd.h>

typedef struct {
    void *addr;
    size_t len;
} store_map;

/* Map 'path' read-only; on failure stop with the reason. */
static void map_file(SEXP path, store_map *m)
{
    const char *p = CHAR(STRING_ELT(path, 0));
    int fd = open(p, O_RDONLY);
    if (fd < 0)
        Rf_error("dbSNP store: cannot open '%s': %s", p, strerror(errno));
    struct stat st;
    if (fstat(fd, &st) != 0) {
        int e = errno;
        close(fd);
        Rf_error("dbSNP store: cannot stat '%s': %s", p, strerror(e));
    }
    m->len = (size_t) st.st_size;
    m->addr = NULL;
    if (m->len > 0) {
        void *a = mmap(NULL, m->len, PROT_READ, MAP_SHARED, fd, 0);
        if (a == MAP_FAILED) {
            int e = errno;
            close(fd);
            Rf_error("dbSNP store: cannot map '%s': %s", p, strerror(e));
        }
        m->addr = a;
    }
    close(fd);
}

static void unmap_file(store_map *m)
{
    if (m->addr != NULL)
        munmap(m->addr, m->len);
    m->addr = NULL;
}

/* rs numbers (double or integer) -> 1-based rows, NA where the map has no row
 * for that number (not whole, negative, beyond the map, or absent). */
SEXP C_store_rs_to_row(SEXP path, SEXP ids)
{
    R_xlen_t n = XLENGTH(ids);
    SEXP ans = PROTECT(Rf_allocVector(INTSXP, n));
    int *out = INTEGER(ans);
    store_map m;
    map_file(path, &m);
    const int32_t *map = (const int32_t *) m.addr;
    double nmap = (double) (m.len / sizeof(int32_t));
    if (TYPEOF(ids) == REALSXP) {
        const double *v = REAL(ids);
        for (R_xlen_t i = 0; i < n; i++) {
            double x = v[i];
            int32_t r = 0;
            if (!ISNAN(x) && x >= 0 && x < nmap && x == floor(x))
                r = map[(size_t) x];
            out[i] = r > 0 ? r : NA_INTEGER;
        }
    } else if (TYPEOF(ids) == INTSXP) {
        const int *v = INTEGER(ids);
        for (R_xlen_t i = 0; i < n; i++) {
            int x = v[i];
            int32_t r = 0;
            if (x != NA_INTEGER && x >= 0 && (double) x < nmap)
                r = map[(size_t) x];
            out[i] = r > 0 ? r : NA_INTEGER;
        }
    } else {
        unmap_file(&m);
        Rf_error("dbSNP store: ids must be double or integer");
    }
    unmap_file(&m);
    UNPROTECT(1);
    return ans;
}

/* Check 1-based rows against a file of 'nrow' values; the first bad index. */
static R_xlen_t first_bad_row(const int *r, R_xlen_t n, size_t nrow)
{
    for (R_xlen_t i = 0; i < n; i++)
        if (r[i] == NA_INTEGER || r[i] < 1 || (size_t) r[i] > nrow)
            return i;
    return -1;
}

/* The int32 values at 1-based rows. */
SEXP C_store_int32_at(SEXP path, SEXP rows)
{
    if (TYPEOF(rows) != INTSXP)
        Rf_error("dbSNP store: rows must be integer");
    R_xlen_t n = XLENGTH(rows);
    SEXP ans = PROTECT(Rf_allocVector(INTSXP, n));
    int *out = INTEGER(ans);
    const int *r = INTEGER(rows);
    store_map m;
    map_file(path, &m);
    size_t nrow = m.len / sizeof(int32_t);
    R_xlen_t bad = first_bad_row(r, n, nrow);
    if (bad >= 0) {
        unmap_file(&m);
        Rf_error("dbSNP store: row index %d is outside the store", r[bad]);
    }
    const int32_t *v = (const int32_t *) m.addr;
    for (R_xlen_t i = 0; i < n; i++)
        out[i] = v[(size_t) r[i] - 1];
    unmap_file(&m);
    UNPROTECT(1);
    return ans;
}

/* The bytes at 1-based rows, as a raw vector. */
SEXP C_store_byte_at(SEXP path, SEXP rows)
{
    if (TYPEOF(rows) != INTSXP)
        Rf_error("dbSNP store: rows must be integer");
    R_xlen_t n = XLENGTH(rows);
    SEXP ans = PROTECT(Rf_allocVector(RAWSXP, n));
    Rbyte *out = RAW(ans);
    const int *r = INTEGER(rows);
    store_map m;
    map_file(path, &m);
    R_xlen_t bad = first_bad_row(r, n, m.len);
    if (bad >= 0) {
        unmap_file(&m);
        Rf_error("dbSNP store: row index %d is outside the store", r[bad]);
    }
    const unsigned char *v = (const unsigned char *) m.addr;
    for (R_xlen_t i = 0; i < n; i++)
        out[i] = v[(size_t) r[i] - 1];
    unmap_file(&m);
    UNPROTECT(1);
    return ans;
}

/* Write the rs -> row map for the rowid tables (a list of integer or double
 * vectors, taken in order, rows numbered across them from 1) to 'path', a
 * file of 'size' int32 entries. Stops, leaving a partial file the caller
 * removes, when an rs number is not a whole number in [0, size) or appears
 * twice. Returns the number of rows written. */
SEXP C_store_build_map(SEXP path, SEXP tables, SEXP size)
{
    const char *p = CHAR(STRING_ELT(path, 0));
    double dsize = Rf_asReal(size);
    if (!(dsize >= 1) || dsize > 4.0e9)
        Rf_error("dbSNP store: invalid map size");
    size_t nmap = (size_t) dsize;
    size_t len = nmap * sizeof(int32_t);
    R_xlen_t ntab = XLENGTH(tables);
    for (R_xlen_t k = 0; k < ntab; k++) {
        SEXP t = VECTOR_ELT(tables, k);
        if (TYPEOF(t) != INTSXP && TYPEOF(t) != REALSXP)
            Rf_error("dbSNP store: rowid table %d is not numeric", (int) k + 1);
    }
    int fd = open(p, O_RDWR | O_CREAT | O_TRUNC, 0644);
    if (fd < 0)
        Rf_error("dbSNP store: cannot create '%s': %s", p, strerror(errno));
    if (ftruncate(fd, (off_t) len) != 0) {
        int e = errno;
        close(fd);
        Rf_error("dbSNP store: cannot size '%s': %s", p, strerror(e));
    }
    void *a = mmap(NULL, len, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
    if (a == MAP_FAILED) {
        int e = errno;
        close(fd);
        Rf_error("dbSNP store: cannot map '%s': %s", p, strerror(e));
    }
    close(fd);
    int32_t *map = (int32_t *) a;
    double row = 0;                       /* rows written so far */
    const char *why = NULL;
    double bad = 0;
    for (R_xlen_t k = 0; k < ntab && why == NULL; k++) {
        SEXP t = VECTOR_ELT(tables, k);
        R_xlen_t n = XLENGTH(t);
        const int *iv = TYPEOF(t) == INTSXP ? INTEGER(t) : NULL;
        const double *dv = TYPEOF(t) == REALSXP ? REAL(t) : NULL;
        for (R_xlen_t i = 0; i < n; i++) {
            double x = iv ? (iv[i] == NA_INTEGER ? NAN : (double) iv[i]) : dv[i];
            if (ISNAN(x) || x < 0 || x >= dsize || x != floor(x)) {
                why = "an rs number that is not a whole number within the map";
                bad = x;
                break;
            }
            if (row + 1 > 2147483647.0) {
                why = "more rows than an int32 row index holds";
                break;
            }
            size_t j = (size_t) x;
            if (map[j] != 0) {
                why = "an rs number on two rows";
                bad = x;
                break;
            }
            row += 1;
            map[j] = (int32_t) row;
        }
    }
    int ok = why == NULL && msync(a, len, MS_SYNC) == 0;
    munmap(a, len);
    if (why != NULL)
        Rf_error("dbSNP store: the rowid tables hold %s (%.15g); no store written",
                 why, bad);
    if (!ok)
        Rf_error("dbSNP store: cannot write '%s'", p);
    return Rf_ScalarReal(row);
}

#else /* _WIN32: no mmap; the R side never calls these on Windows. */

static SEXP no_store(void)
{
    Rf_error("dbSNP store: not available on Windows");
    return R_NilValue;
}
SEXP C_store_rs_to_row(SEXP path, SEXP ids) { return no_store(); }
SEXP C_store_int32_at(SEXP path, SEXP rows) { return no_store(); }
SEXP C_store_byte_at(SEXP path, SEXP rows) { return no_store(); }
SEXP C_store_build_map(SEXP path, SEXP tables, SEXP size) { return no_store(); }

#endif
