/* Reference bases read straight from a UCSC .2bit file (R/twobit_alleles.R).
 *
 * The file is a header (signature 0x1A412743 in either byte order, version
 * 0 with 32-bit or 1 with 64-bit offsets, sequence count, reserved), an
 * index of (name, offset) pairs, and per sequence: its length, its blocks
 * of N, its mask blocks, a reserved word and the bases packed 2 bits each
 * (T, C, A, G = 0..3, first base in the high bits). Mask blocks only
 * lower-case bases, which a DNAString does not keep, so they are skipped.
 *
 * Plain C stdio reads, so it works on Linux, macOS and Windows. Any
 * problem (a file that does not parse, a sequence it lacks, a position
 * outside a sequence) returns NULL, and the R side takes BSgenome's path. */
#include <R.h>
#include <Rinternals.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <limits.h>
#ifndef _WIN32
#include <sys/types.h>             /* off_t */
#endif

#define TWOBIT_SIG 0x1A412743u
#define TWOBIT_WIN 65536

typedef struct {
    FILE *f;
    int swap;
} tb_file;

static uint32_t bswap32(uint32_t x)
{
    return ((x & 0xFFu) << 24) | ((x & 0xFF00u) << 8) |
        ((x >> 8) & 0xFF00u) | (x >> 24);
}

static int tb_seek(tb_file *t, uint64_t off)
{
#ifdef _WIN32
    if (off > (uint64_t) INT64_MAX) return -1;
    return _fseeki64(t->f, (__int64) off, SEEK_SET);
#else
    /* off_t may be 32 bits (32-bit systems without large-file support):
     * refuse an offset that does not survive the conversion, so the caller
     * returns NULL and BSgenome's reader is used. */
    if (off > (uint64_t) INT64_MAX) return -1;
    off_t o = (off_t) off;
    if (o < 0 || (uint64_t) o != off) return -1;
    return fseeko(t->f, o, SEEK_SET);
#endif
}

static int tb_u32(tb_file *t, uint32_t *v)
{
    unsigned char b[4];
    if (fread(b, 1, 4, t->f) != 4) return -1;
    uint32_t x = (uint32_t) b[0] | ((uint32_t) b[1] << 8) |
        ((uint32_t) b[2] << 16) | ((uint32_t) b[3] << 24);
    *v = t->swap ? bswap32(x) : x;
    return 0;
}

typedef struct {
    uint32_t pos0;  /* 0-based position */
    int row;        /* 0-based row of the result */
} tb_query;

static int cmp_query(const void *a, const void *b)
{
    uint32_t x = ((const tb_query *) a)->pos0, y = ((const tb_query *) b)->pos0;
    return (x > y) - (x < y);
}

typedef struct {
    uint32_t start, size;
} tb_block;

static int cmp_block(const void *a, const void *b)
{
    uint32_t x = ((const tb_block *) a)->start, y = ((const tb_block *) b)->start;
    return (x > y) - (x < y);
}

/* Fill out[q.row] (1..5 for A, C, G, T, N) for the queries of one sequence
 * whose record starts at 'off'. 0 on success. */
static int tb_one_sequence(tb_file *t, uint64_t off, tb_query *q, size_t nq,
                           int *out)
{
    uint32_t dna_size, n_count, m_count, reserved;
    if (tb_seek(t, off) != 0 || tb_u32(t, &dna_size) != 0 ||
        tb_u32(t, &n_count) != 0) return -1;
    tb_block *nb = NULL;
    if (n_count > 0) {
        nb = (tb_block *) malloc(sizeof(tb_block) * (size_t) n_count);
        if (nb == NULL) return -1;
        for (uint32_t i = 0; i < n_count; i++)
            if (tb_u32(t, &nb[i].start) != 0) { free(nb); return -1; }
        for (uint32_t i = 0; i < n_count; i++)
            if (tb_u32(t, &nb[i].size) != 0) { free(nb); return -1; }
        qsort(nb, n_count, sizeof(tb_block), cmp_block);
    }
    if (tb_u32(t, &m_count) != 0) { free(nb); return -1; }
    uint64_t dna_off = off + 8u + 8u * (uint64_t) n_count + 4u +
        8u * (uint64_t) m_count + 4u;
    if (tb_seek(t, dna_off - 4u) != 0 || tb_u32(t, &reserved) != 0) {
        free(nb);
        return -1;
    }
    uint64_t packed = ((uint64_t) dna_size + 3u) / 4u;
    for (size_t i = 0; i < nq; i++)
        if (q[i].pos0 >= dna_size) { free(nb); return -1; }
    int sorted = 1;
    for (size_t i = 1; i < nq && sorted; i++)
        if (q[i].pos0 < q[i - 1].pos0) sorted = 0;
    if (!sorted) qsort(q, nq, sizeof(tb_query), cmp_query);

    unsigned char *win = (unsigned char *) malloc(TWOBIT_WIN);
    if (win == NULL) { free(nb); return -1; }
    uint64_t win_start = 0, win_len = 0;
    int have = 0;
    size_t k = 0;  /* N blocks before the current query */
    static const int code_to_base[4] = {4, 2, 1, 3};  /* T C A G -> A=1 C=2 G=3 T=4 */
    for (size_t i = 0; i < nq; i++) {
        uint32_t p = q[i].pos0;
        while (k < n_count && (uint64_t) nb[k].start + nb[k].size <= p) k++;
        int in_n = 0;
        for (size_t j = k; j < n_count && nb[j].start <= p; j++)
            if ((uint64_t) nb[j].start + nb[j].size > p) { in_n = 1; break; }
        if (in_n) { out[q[i].row] = 5; continue; }
        uint64_t byte = (uint64_t) p / 4u;
        if (!have || byte < win_start || byte >= win_start + win_len) {
            win_start = byte - byte % TWOBIT_WIN;
            win_len = packed - win_start;
            if (win_len > TWOBIT_WIN) win_len = TWOBIT_WIN;
            if (tb_seek(t, dna_off + win_start) != 0 ||
                fread(win, 1, (size_t) win_len, t->f) != (size_t) win_len) {
                free(win); free(nb);
                return -1;
            }
            have = 1;
        }
        unsigned char b = win[byte - win_start];
        int code = (b >> (6 - 2 * (p % 4u))) & 3;
        out[q[i].row] = code_to_base[code];
    }
    free(win);
    free(nb);
    return 0;
}

/* path: the .2bit file; names: the file's names of the sequences queried;
 * group: per position, its 1-based index into names; pos: 1-based
 * positions. Returns an integer vector, 1..5 for A, C, G, T, N, or NULL. */
SEXP C_twobit_bases(SEXP path, SEXP names, SEXP group, SEXP pos)
{
    if (TYPEOF(path) != STRSXP || XLENGTH(path) != 1 ||
        STRING_ELT(path, 0) == NA_STRING ||
        TYPEOF(names) != STRSXP || TYPEOF(group) != INTSXP ||
        TYPEOF(pos) != INTSXP || XLENGTH(group) != XLENGTH(pos))
        return R_NilValue;
    R_xlen_t n = XLENGTH(pos);
    if (n > INT_MAX) return R_NilValue;
    int ng = LENGTH(names);
    const int *g = INTEGER(group), *ps = INTEGER(pos);
    for (R_xlen_t i = 0; i < n; i++)
        if (g[i] == NA_INTEGER || g[i] < 1 || g[i] > ng ||
            ps[i] == NA_INTEGER || ps[i] < 1)
            return R_NilValue;

    /* Allocate all R-managed memory before fopen so an R error cannot leak t.f. */
    uint64_t *offs = (uint64_t *) R_alloc((size_t) ng + 1, sizeof(uint64_t));
    int *found = (int *) R_alloc((size_t) ng + 1, sizeof(int));
    R_xlen_t *start = (R_xlen_t *) R_alloc((size_t) ng + 1, sizeof(R_xlen_t));
    tb_query *q = (tb_query *) R_alloc((size_t) n + 1, sizeof(tb_query));
    R_xlen_t *fill = (R_xlen_t *) R_alloc((size_t) ng + 1, sizeof(R_xlen_t));
    SEXP ans = PROTECT(Rf_allocVector(INTSXP, n));
    int *out = INTEGER(ans);

    tb_file t;
    t.f = fopen(CHAR(STRING_ELT(path, 0)), "rb");
    if (t.f == NULL) { UNPROTECT(1); return R_NilValue; }
    t.swap = 0;
    uint32_t sig, version, count, reserved;
    if (tb_u32(&t, &sig) != 0) { fclose(t.f); UNPROTECT(1); return R_NilValue; }
    if (sig != TWOBIT_SIG) {
        if (bswap32(sig) != TWOBIT_SIG) { fclose(t.f); UNPROTECT(1); return R_NilValue; }
        t.swap = 1;
    }
    if (tb_u32(&t, &version) != 0 || version > 1 ||
        tb_u32(&t, &count) != 0 || tb_u32(&t, &reserved) != 0) {
        fclose(t.f);
        UNPROTECT(1);
        return R_NilValue;
    }
    /* the offset of each queried sequence, from the index */
    for (int j = 0; j < ng; j++) found[j] = 0;
    char name[256];
    for (uint32_t i = 0; i < count; i++) {
        int len = fgetc(t.f);
        if (len == EOF || (len > 0 &&
                           fread(name, 1, (size_t) len, t.f) != (size_t) len)) {
            fclose(t.f);
            UNPROTECT(1);
            return R_NilValue;
        }
        name[len] = '\0';
        uint64_t off;
        uint32_t lo, hi = 0;
        if (version == 1) {
            if (tb_u32(&t, &lo) != 0 || tb_u32(&t, &hi) != 0) {
                fclose(t.f);
                UNPROTECT(1);
                return R_NilValue;
            }
            /* 64-bit offsets: low word first in little-endian files */
            off = t.swap ? (((uint64_t) lo << 32) | hi) :
                (((uint64_t) hi << 32) | lo);
        } else {
            if (tb_u32(&t, &lo) != 0) { fclose(t.f); UNPROTECT(1); return R_NilValue; }
            off = lo;
        }
        for (int j = 0; j < ng; j++) {
            SEXP s = STRING_ELT(names, j);
            if (!found[j] && s != NA_STRING && LENGTH(s) == len &&
                memcmp(CHAR(s), name, (size_t) len) == 0) {
                offs[j] = off;
                found[j] = 1;
            }
        }
    }
    /* the queries grouped by sequence (counting sort, stable) */
    for (int j = 0; j <= ng; j++) start[j] = 0;
    for (R_xlen_t i = 0; i < n; i++) start[g[i]]++;
    for (int j = 1; j <= ng; j++) start[j] += start[j - 1];
    for (int j = 0; j < ng; j++)
        if (start[j + 1] > start[j] && !found[j]) {
            fclose(t.f);
            UNPROTECT(1);
            return R_NilValue;
        }
    for (int j = 0; j < ng; j++) fill[j] = start[j];
    for (R_xlen_t i = 0; i < n; i++) {
        R_xlen_t at = fill[g[i] - 1]++;
        q[at].pos0 = (uint32_t) (ps[i] - 1);
        q[at].row = (int) i;
    }
    for (int j = 0; j < ng; j++) {
        size_t nq = (size_t) (start[j + 1] - start[j]);
        if (nq == 0) continue;
        if (tb_one_sequence(&t, offs[j], q + start[j], nq, out) != 0) {
            fclose(t.f);
            UNPROTECT(1);
            return R_NilValue;
        }
    }
    fclose(t.f);
    UNPROTECT(1);
    return ans;
}
