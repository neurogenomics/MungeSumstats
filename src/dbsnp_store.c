/* The dbSNP store's reader and builder (R/dbsnp_store.R, R/prebuild_tables.R).
 *
 * A store holds flat native-endian files, one value per row of a SNPlocs
 * package's table, in its row order: positions (int32), allele codes (one
 * byte) and rs numbers (unsigned 32-bit, so 0..4294967295), plus a
 * direct-address map from rs number to row (int32, 1-based row, 0 where no
 * row has that rs number). The reader maps a file read-only and gathers the
 * values at the requested rows, or finds the rows whose position lies in a
 * range by binary search (positions are sorted within each sequence). Mapping a file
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

/* Validate a single non-NA character path and return its C string. */
static const char *check_path(SEXP path)
{
    if (TYPEOF(path) != STRSXP || XLENGTH(path) != 1 ||
        STRING_ELT(path, 0) == NA_STRING)
        Rf_error("dbSNP store: path must be a single non-NA string");
    return CHAR(STRING_ELT(path, 0));
}

/* Map 'path' read-only; on failure stop with the reason. */
static void map_file(SEXP path, store_map *m)
{
    const char *p = check_path(path);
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

/* The unsigned 32-bit values at 1-based rows: as integers when 'as_double' is
 * FALSE (every value must then be at most INT_MAX), as doubles otherwise. */
SEXP C_store_uint32_at(SEXP path, SEXP rows, SEXP as_double)
{
    if (TYPEOF(rows) != INTSXP)
        Rf_error("dbSNP store: rows must be integer");
    int dbl = Rf_asLogical(as_double) == TRUE;
    R_xlen_t n = XLENGTH(rows);
    SEXP ans = PROTECT(Rf_allocVector(dbl ? REALSXP : INTSXP, n));
    const int *r = INTEGER(rows);
    store_map m;
    map_file(path, &m);
    size_t nrow = m.len / sizeof(uint32_t);
    R_xlen_t bad = first_bad_row(r, n, nrow);
    if (bad >= 0) {
        unmap_file(&m);
        Rf_error("dbSNP store: row index %d is outside the store", r[bad]);
    }
    const uint32_t *v = (const uint32_t *) m.addr;
    if (dbl) {
        double *out = REAL(ans);
        for (R_xlen_t i = 0; i < n; i++)
            out[i] = (double) v[(size_t) r[i] - 1];
    } else {
        int *out = INTEGER(ans);
        for (R_xlen_t i = 0; i < n; i++) {
            uint32_t x = v[(size_t) r[i] - 1];
            if (x > (uint32_t) INT32_MAX) {
                unmap_file(&m);
                Rf_error("dbSNP store: rs number %.0f does not fit an integer",
                         (double) x);
            }
            out[i] = (int) x;
        }
    }
    unmap_file(&m);
    UNPROTECT(1);
    return ans;
}

/* TRUE when the int32 positions of rows first[k]..last[k] (1-based,
 * inclusive) are in ascending order for every k. */
SEXP C_store_pos_sorted(SEXP path, SEXP first, SEXP last)
{
    R_xlen_t nseq = XLENGTH(first);
    if (TYPEOF(first) != REALSXP || TYPEOF(last) != REALSXP ||
        XLENGTH(last) != nseq)
        Rf_error("dbSNP store: first and last must be doubles of one length");
    store_map m;
    map_file(path, &m);
    size_t nrow = m.len / sizeof(int32_t);
    const int32_t *pos = (const int32_t *) m.addr;
    int ok = 1;
    for (R_xlen_t k = 0; k < nseq && ok; k++) {
        double f = REAL(first)[k], l = REAL(last)[k];
        if (!(f >= 1 && l >= f && l <= (double) nrow)) {
            ok = 0;
            break;
        }
        for (size_t i = (size_t) f; i < (size_t) l; i++) {
            if (pos[i] < pos[i - 1]) {
                ok = 0;
                break;
            }
        }
    }
    unmap_file(&m);
    return Rf_ScalarLogical(ok);
}

/* The open-time spot check of a store (dbsnp_store_spot_check in
 * R/dbsnp_store.R) at the 1-based 'rows', which come in (first, last)
 * pairs: 0 when they look right, else the first failed test: 1 a position
 * NA or below 1; 2 (only when 'sorted') a pair's first position above its
 * last; 3 an allele byte for which 'codes' (a 256-long logical table, by
 * byte value) is FALSE; 4 an rs number that rs_map does not map back to its
 * row. A row outside a file stops with the error the gathers above give. */
SEXP C_store_spot_check(SEXP pos_path, SEXP alleles_path, SEXP rs_path,
                        SEXP map_path, SEXP rows, SEXP sorted, SEXP codes)
{
    if (TYPEOF(rows) != INTSXP)
        Rf_error("dbSNP store: rows must be integer");
    if (TYPEOF(codes) != LGLSXP || XLENGTH(codes) != 256)
        Rf_error("dbSNP store: codes must be a logical vector of 256");
    int srt = Rf_asLogical(sorted) == TRUE;
    R_xlen_t n = XLENGTH(rows);
    const int *r = INTEGER(rows);
    const int *ok = LOGICAL(codes);
    int code = 0;
    R_xlen_t bad;
    store_map m;

    map_file(pos_path, &m);
    bad = first_bad_row(r, n, m.len / sizeof(int32_t));
    if (bad >= 0) {
        unmap_file(&m);
        Rf_error("dbSNP store: row index %d is outside the store", r[bad]);
    }
    const int32_t *pos = (const int32_t *) m.addr;
    for (R_xlen_t i = 0; i < n && !code; i++) {
        int32_t v = pos[(size_t) r[i] - 1];
        if (v == NA_INTEGER || v < 1) code = 1;
    }
    for (R_xlen_t i = 0; srt && i + 1 < n && !code; i += 2)
        if (pos[(size_t) r[i] - 1] > pos[(size_t) r[i + 1] - 1]) code = 2;
    unmap_file(&m);
    if (code) return Rf_ScalarInteger(code);

    map_file(alleles_path, &m);
    bad = first_bad_row(r, n, m.len);
    if (bad >= 0) {
        unmap_file(&m);
        Rf_error("dbSNP store: row index %d is outside the store", r[bad]);
    }
    const unsigned char *al = (const unsigned char *) m.addr;
    for (R_xlen_t i = 0; i < n && !code; i++)
        if (ok[al[(size_t) r[i] - 1]] != TRUE) code = 3;
    unmap_file(&m);
    if (code) return Rf_ScalarInteger(code);

    /* the rs numbers first, then the map (both files mapped at once) */
    double *rs = (double *) R_alloc((size_t) (n > 0 ? n : 1), sizeof(double));
    map_file(rs_path, &m);
    bad = first_bad_row(r, n, m.len / sizeof(uint32_t));
    if (bad >= 0) {
        unmap_file(&m);
        Rf_error("dbSNP store: row index %d is outside the store", r[bad]);
    }
    const uint32_t *rv = (const uint32_t *) m.addr;
    for (R_xlen_t i = 0; i < n; i++)
        rs[i] = (double) rv[(size_t) r[i] - 1];
    unmap_file(&m);
    map_file(map_path, &m);
    const int32_t *map = (const int32_t *) m.addr;
    double nmap = (double) (m.len / sizeof(int32_t));
    for (R_xlen_t i = 0; i < n && !code; i++) {
        int32_t back = rs[i] < nmap ? map[(size_t) rs[i]] : 0;
        if (back != r[i]) code = 4;
    }
    unmap_file(&m);
    return Rf_ScalarInteger(code);
}

typedef struct {
    size_t lo, hi;                        /* 0-based rows [lo, hi) */
} row_run;

static int cmp_run(const void *a, const void *b)
{
    const row_run *x = (const row_run *) a, *y = (const row_run *) b;
    if (x->lo != y->lo) return x->lo < y->lo ? -1 : 1;
    if (x->hi != y->hi) return x->hi < y->hi ? -1 : 1;
    return 0;
}

/* First index in pos[lo, hi) whose value is >= v (pos ascending). */
static size_t lower_bound(const int32_t *pos, size_t lo, size_t hi, double v)
{
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if ((double) pos[mid] < v) lo = mid + 1; else hi = mid;
    }
    return lo;
}

/* First index in pos[lo, hi) whose value is > v (pos ascending). */
static size_t upper_bound(const int32_t *pos, size_t lo, size_t hi, double v)
{
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if ((double) pos[mid] <= v) lo = mid + 1; else hi = mid;
    }
    return lo;
}

/* The 1-based rows, ascending and distinct, whose position p satisfies
 * start[i] <= p <= end[i] for some range i on sequence seq[i] (1-based index
 * into first/last, the 1-based rows each sequence spans; NA: no rows).
 * Positions must be ascending within each sequence. */
SEXP C_store_overlap_rows(SEXP path, SEXP first, SEXP last, SEXP seq,
                          SEXP start, SEXP end)
{
    R_xlen_t nseq = XLENGTH(first), n = XLENGTH(seq);
    if (TYPEOF(first) != REALSXP || TYPEOF(last) != REALSXP ||
        XLENGTH(last) != nseq || TYPEOF(seq) != INTSXP ||
        TYPEOF(start) != INTSXP || TYPEOF(end) != INTSXP ||
        XLENGTH(start) != n || XLENGTH(end) != n)
        Rf_error("dbSNP store: invalid arguments to the overlap search");
    /* Allocate before mapping so an R_alloc error cannot leak the mmap. */
    row_run *runs = (row_run *) R_alloc(n > 0 ? (size_t) n : 1,
                                        sizeof(row_run));
    store_map m;
    map_file(path, &m);
    size_t nrow = m.len / sizeof(int32_t);
    const int32_t *pos = (const int32_t *) m.addr;
    for (R_xlen_t k = 0; k < nseq; k++) {
        double f = REAL(first)[k], l = REAL(last)[k];
        if (!(f >= 1 && l >= f && l <= (double) nrow)) {
            unmap_file(&m);
            Rf_error("dbSNP store: a sequence's rows are outside the store");
        }
    }
    size_t nrun = 0;
    const int *sq = INTEGER(seq), *st = INTEGER(start), *en = INTEGER(end);
    for (R_xlen_t i = 0; i < n; i++) {
        int k = sq[i];
        if (k == NA_INTEGER || st[i] == NA_INTEGER || en[i] == NA_INTEGER)
            continue;
        if (k < 1 || k > nseq) {
            unmap_file(&m);
            Rf_error("dbSNP store: invalid sequence index");
        }
        size_t lo = (size_t) REAL(first)[k - 1] - 1;
        size_t hi = (size_t) REAL(last)[k - 1];
        size_t a = lower_bound(pos, lo, hi, (double) st[i]);
        size_t b = upper_bound(pos, a, hi, (double) en[i]);
        if (a < b) {
            runs[nrun].lo = a;
            runs[nrun].hi = b;
            nrun++;
        }
    }
    unmap_file(&m);
    qsort(runs, nrun, sizeof(row_run), cmp_run);
    /* merge overlapping runs, then count */
    size_t nmerged = 0;
    double total = 0;
    for (size_t i = 0; i < nrun; i++) {
        if (nmerged > 0 && runs[i].lo <= runs[nmerged - 1].hi) {
            if (runs[i].hi > runs[nmerged - 1].hi)
                runs[nmerged - 1].hi = runs[i].hi;
        } else {
            runs[nmerged++] = runs[i];
        }
    }
    for (size_t i = 0; i < nmerged; i++)
        total += (double) (runs[i].hi - runs[i].lo);
    if (total > (double) R_XLEN_T_MAX)
        Rf_error("dbSNP store: too many rows overlap the ranges");
    SEXP ans = PROTECT(Rf_allocVector(INTSXP, (R_xlen_t) total));
    int *out = INTEGER(ans);
    R_xlen_t j = 0;
    for (size_t i = 0; i < nmerged; i++)
        for (size_t r = runs[i].lo; r < runs[i].hi; r++)
            out[j++] = (int) (r + 1);
    UNPROTECT(1);
    return ans;
}

/* Write the rowid tables (a list of integer or double vectors, in order) to
 * 'path' as unsigned 32-bit values. Stops, leaving a partial file the caller
 * removes, when a value is not a whole number in 0..4294967295. Returns the
 * number of values written. */
SEXP C_store_write_u32(SEXP path, SEXP tables)
{
    const char *p = check_path(path);
    R_xlen_t ntab = XLENGTH(tables);
    for (R_xlen_t k = 0; k < ntab; k++) {
        SEXP t = VECTOR_ELT(tables, k);
        if (TYPEOF(t) != INTSXP && TYPEOF(t) != REALSXP)
            Rf_error("dbSNP store: rowid table %d is not numeric", (int) k + 1);
    }
    /* Allocate buffer before fopen so an R_alloc error cannot leak f. */
    enum { BUF = 1 << 16 };
    uint32_t *buf = (uint32_t *) R_alloc(BUF, sizeof(uint32_t));
    FILE *f = fopen(p, "wb");
    if (f == NULL)
        Rf_error("dbSNP store: cannot create '%s': %s", p, strerror(errno));
    size_t nbuf = 0;
    double written = 0;
    const char *why = NULL;
    double bad = 0;
    for (R_xlen_t k = 0; k < ntab && why == NULL; k++) {
        SEXP t = VECTOR_ELT(tables, k);
        R_xlen_t n = XLENGTH(t);
        const int *iv = TYPEOF(t) == INTSXP ? INTEGER(t) : NULL;
        const double *dv = TYPEOF(t) == REALSXP ? REAL(t) : NULL;
        for (R_xlen_t i = 0; i < n; i++) {
            double x = iv ? (iv[i] == NA_INTEGER ? NAN : (double) iv[i]) : dv[i];
            if (ISNAN(x) || x < 0 || x > 4294967295.0 || x != floor(x)) {
                why = "an rs number that is not a whole number in 0..4294967295";
                bad = x;
                break;
            }
            buf[nbuf++] = (uint32_t) x;
            if (nbuf == BUF) {
                if (fwrite(buf, sizeof(uint32_t), nbuf, f) != nbuf) {
                    why = "a failed write";
                    break;
                }
                written += (double) nbuf;
                nbuf = 0;
            }
        }
    }
    if (why == NULL && nbuf > 0) {
        if (fwrite(buf, sizeof(uint32_t), nbuf, f) != nbuf)
            why = "a failed write";
        else
            written += (double) nbuf;
    }
    if (fclose(f) != 0 && why == NULL)
        why = "a failed write";
    if (why != NULL)
        Rf_error("dbSNP store: the rowid tables hold %s (%.15g); no store written",
                 why, bad);
    return Rf_ScalarReal(written);
}

/* Write the rs -> row map for the rowid tables (a list of integer or double
 * vectors, taken in order, rows numbered across them from 1) to 'path', a
 * file of 'size' int32 entries. Stops, leaving a partial file the caller
 * removes, when an rs number is not a whole number in [0, size) or appears
 * twice. Returns the number of rows written. */
SEXP C_store_build_map(SEXP path, SEXP tables, SEXP size)
{
    const char *p = check_path(path);
    double dsize = Rf_asReal(size);
    /* rs numbers 0..4294967295, as rs_by_row holds them */
    if (!(dsize >= 1) || dsize > 4294967296.0)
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
SEXP C_store_uint32_at(SEXP path, SEXP rows, SEXP as_double)
{ return no_store(); }
SEXP C_store_pos_sorted(SEXP path, SEXP first, SEXP last) { return no_store(); }
SEXP C_store_overlap_rows(SEXP path, SEXP first, SEXP last, SEXP seq,
                          SEXP start, SEXP end) { return no_store(); }
SEXP C_store_write_u32(SEXP path, SEXP tables) { return no_store(); }
SEXP C_store_spot_check(SEXP pos_path, SEXP alleles_path, SEXP rs_path,
                        SEXP map_path, SEXP rows, SEXP sorted, SEXP codes)
{ return no_store(); }

#endif

/* TRUE when every byte of the raw vector x has TRUE in 'codes', a logical
 * table of 256 entries indexed by byte value (the allele codes a store may
 * hold; dbsnp_store_alleles in R/dbsnp_store.R). */
SEXP C_raw_all_coded(SEXP x, SEXP codes)
{
    if (TYPEOF(x) != RAWSXP)
        Rf_error("x must be a raw vector");
    if (TYPEOF(codes) != LGLSXP || XLENGTH(codes) != 256)
        Rf_error("codes must be a logical vector of 256");
    R_xlen_t n = XLENGTH(x);
    const Rbyte *v = RAW(x);
    const int *ok = LOGICAL(codes);
    for (R_xlen_t i = 0; i < n; i++)
        if (ok[v[i]] != TRUE) return Rf_ScalarLogical(FALSE);
    return Rf_ScalarLogical(TRUE);
}
