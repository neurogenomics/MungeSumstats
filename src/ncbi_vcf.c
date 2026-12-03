/* The NCBI dbSNP VCF reader behind prebuild_tables(source = "ncbi")
 * (R/prebuild_tables_ncbi.R).
 *
 * R reads the (gzip or bgzip) VCF through a gzfile connection and hands it
 * here in chunks of bytes; this file splits them into lines and keeps the
 * single-nucleotide variants of the sequences it is given, as a SNPlocs
 * package does: one row per line whose ID is an rs number, whose REF is one
 * of A, C, G, T, N and whose ALT is "." or a comma-separated list of such
 * bases. A row's allele code is the IUPAC code of the set {REF, ALT...},
 * where an ALT N adds nothing and a REF N makes the code N (as the SNPlocs
 * packages have them).
 * Rows go to three files per sequence (positions int32, allele codes one
 * byte, rs numbers unsigned 32-bit, native-endian), in the order the VCF
 * gives them; R concatenates them in the store's sequence order. Memory use
 * is bounded by the longest line. Only stdio is used, so this compiles on
 * every system; prebuild_tables() itself runs on Linux and macOS only.
 *
 * The rs -> row map is then built from the concatenated rs file
 * (C_store_map_from_file, POSIX mmap): rows whose rs number a later row
 * also holds are returned, and C_store_drop_rows removes them from the
 * three files, so each rs number keeps its last row (an rs in the
 * pseudoautosomal regions, on X and on Y in the VCF, stays on Y, as in the
 * SNPlocs packages). */
#include <R.h>
#include <Rinternals.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <errno.h>

#define VCF_MAX_SEQ 64

typedef struct {
    int nseq;
    char *acc[VCF_MAX_SEQ];          /* contig names (RefSeq accessions) */
    size_t acclen[VCF_MAX_SEQ];
    char *dir;                       /* where the per-sequence files go */
    FILE *f[VCF_MAX_SEQ][3];         /* pos, alleles, rs */
    double rows[VCF_MAX_SEQ];
    int32_t last_pos[VCF_MAX_SEQ];
    int unsorted[VCF_MAX_SEQ];
    char *carry;                     /* an incomplete line from the last chunk */
    size_t ncarry, capcarry;
    int last_seq;                    /* the last contig matched, or -1 */
    char unknown[256];               /* the last contig not kept */
    size_t nunknown;
    double lines, header, kept, skip_contig, skip_not_snv, skip_no_rs,
        rs_too_large, bad_line;
    double max_rs;
    double first_too_large;
    int closed;
} vcf_state;

static void vcf_close_files(vcf_state *s)
{
    for (int k = 0; k < s->nseq; k++)
        for (int j = 0; j < 3; j++)
            if (s->f[k][j] != NULL) {
                fclose(s->f[k][j]);
                s->f[k][j] = NULL;
            }
}

static void vcf_free(vcf_state *s)
{
    if (s == NULL) return;
    vcf_close_files(s);
    for (int k = 0; k < s->nseq; k++) free(s->acc[k]);
    free(s->dir);
    free(s->carry);
    free(s);
}

static void vcf_finalizer(SEXP xp)
{
    vcf_state *s = (vcf_state *) R_ExternalPtrAddr(xp);
    vcf_free(s);
    R_ClearExternalPtr(xp);
}

static vcf_state *vcf_get(SEXP xp)
{
    if (TYPEOF(xp) != EXTPTRSXP)
        Rf_error("NCBI VCF reader: not a reader");
    vcf_state *s = (vcf_state *) R_ExternalPtrAddr(xp);
    if (s == NULL || s->closed)
        Rf_error("NCBI VCF reader: the reader is closed");
    return s;
}

/* A reader writing per-sequence files into 'dir' for the contigs named in
 * 'accessions' (sequence k is accessions[k], files seq<k>.pos/.all/.rs). */
SEXP C_vcf_open(SEXP dir, SEXP accessions)
{
    if (TYPEOF(dir) != STRSXP || XLENGTH(dir) != 1 ||
        STRING_ELT(dir, 0) == NA_STRING)
        Rf_error("NCBI VCF reader: dir must be one path");
    if (TYPEOF(accessions) != STRSXP || XLENGTH(accessions) < 1 ||
        XLENGTH(accessions) > VCF_MAX_SEQ)
        Rf_error("NCBI VCF reader: 1 to %d contig names are needed",
                 VCF_MAX_SEQ);
    vcf_state *s = (vcf_state *) calloc(1, sizeof(vcf_state));
    if (s == NULL) Rf_error("NCBI VCF reader: out of memory");
    s->nseq = (int) XLENGTH(accessions);
    s->last_seq = -1;
    s->dir = strdup(CHAR(STRING_ELT(dir, 0)));
    int oom = s->dir == NULL;
    for (int k = 0; k < s->nseq && !oom; k++) {
        SEXP a = STRING_ELT(accessions, k);
        if (a == NA_STRING) {
            vcf_free(s);
            Rf_error("NCBI VCF reader: a contig name is NA");
        }
        s->acc[k] = strdup(CHAR(a));
        if (s->acc[k] == NULL) { oom = 1; break; }
        s->acclen[k] = strlen(s->acc[k]);
    }
    if (oom) {
        vcf_free(s);
        Rf_error("NCBI VCF reader: out of memory");
    }
    SEXP xp = PROTECT(R_MakeExternalPtr(s, R_NilValue, R_NilValue));
    R_RegisterCFinalizerEx(xp, vcf_finalizer, TRUE);
    UNPROTECT(1);
    return xp;
}

/* Bits A 1, C 2, G 4, T 8 -> IUPAC code. */
static const char iupac_of_bits[16] = {
    0, 'A', 'C', 'M', 'G', 'R', 'S', 'V', 'T', 'W', 'Y', 'H', 'K', 'D',
    'B', 'N'
};

static int base_bit(char c)
{
    switch (c) {
    case 'A': case 'a': return 1;
    case 'C': case 'c': return 2;
    case 'G': case 'g': return 4;
    case 'T': case 't': return 8;
    default: return 0;
    }
}

static int vcf_seq_of(vcf_state *s, const char *p, size_t len)
{
    if (s->last_seq >= 0 && s->acclen[s->last_seq] == len &&
        memcmp(s->acc[s->last_seq], p, len) == 0)
        return s->last_seq;
    if (s->nunknown == len && memcmp(s->unknown, p, len) == 0)
        return -1;
    for (int k = 0; k < s->nseq; k++)
        if (s->acclen[k] == len && memcmp(s->acc[k], p, len) == 0) {
            s->last_seq = k;
            return k;
        }
    if (len < sizeof(s->unknown)) {
        memcpy(s->unknown, p, len);
        s->nunknown = len;
    }
    return -1;
}

static void vcf_fail(vcf_state *s, const char *fmt, const char *arg)
{
    char msg[512];
    snprintf(msg, sizeof msg, fmt, arg);
    vcf_close_files(s);
    s->closed = 1;
    Rf_error("%s", msg);
}

static void vcf_write(vcf_state *s, int k, int32_t pos, unsigned char code,
                      uint32_t rs)
{
    if (s->f[k][0] == NULL) {
        static const char *ext[3] = {"pos", "all", "rs"};
        for (int j = 0; j < 3; j++) {
            char path[4096];
            snprintf(path, sizeof path, "%s/seq%d.%s", s->dir, k + 1, ext[j]);
            s->f[k][j] = fopen(path, "wb");
            if (s->f[k][j] == NULL)
                vcf_fail(s, "NCBI VCF reader: cannot create a file in %s",
                         s->dir);
        }
    }
    if (fwrite(&pos, 4, 1, s->f[k][0]) != 1 ||
        fwrite(&code, 1, 1, s->f[k][1]) != 1 ||
        fwrite(&rs, 4, 1, s->f[k][2]) != 1)
        vcf_fail(s, "NCBI VCF reader: a write in %s failed (disk full?)",
                 s->dir);
    if (s->rows[k] > 0 && pos < s->last_pos[k]) s->unsorted[k] = 1;
    s->last_pos[k] = pos;
    s->rows[k] += 1;
    s->kept += 1;
    if ((double) rs > s->max_rs) s->max_rs = (double) rs;
}

/* One line, without its newline. */
static void vcf_line(vcf_state *s, const char *p, size_t n)
{
    if (n > 0 && p[n - 1] == '\r') n--;
    if (n == 0) return;
    if (p[0] == '#') { s->header += 1; return; }
    s->lines += 1;
    const char *end = p + n;
    /* CHROM */
    const char *t = memchr(p, '\t', n);
    if (t == NULL) { s->bad_line += 1; return; }
    int k = vcf_seq_of(s, p, (size_t) (t - p));
    if (k < 0) { s->skip_contig += 1; return; }
    /* POS */
    const char *q = t + 1;
    double pos = 0;
    int nd = 0;
    while (q < end && *q >= '0' && *q <= '9' && nd < 11) {
        pos = pos * 10 + (*q - '0');
        q++; nd++;
    }
    if (nd == 0 || q >= end || *q != '\t' || pos < 1 || pos > 2147483647.0) {
        s->bad_line += 1;
        return;
    }
    /* ID: rs<digits>, nothing else */
    q++;
    const char *id = q;
    t = memchr(q, '\t', (size_t) (end - q));
    if (t == NULL) { s->bad_line += 1; return; }
    if (t - id < 3 || id[0] != 'r' || id[1] != 's') {
        s->skip_no_rs += 1;
        return;
    }
    double rs = 0;
    int ok = 1;
    for (const char *c = id + 2; c < t; c++) {
        if (*c < '0' || *c > '9' || c - id > 22) { ok = 0; break; }
        rs = rs * 10 + (*c - '0');
    }
    if (!ok) { s->skip_no_rs += 1; return; }
    if (rs > 4294967295.0) {
        if (s->rs_too_large == 0) s->first_too_large = rs;
        s->rs_too_large += 1;
        return;
    }
    /* REF: one base */
    q = t + 1;
    t = memchr(q, '\t', (size_t) (end - q));
    if (t == NULL) { s->bad_line += 1; return; }
    int ref_n = t - q == 1 && (*q == 'N' || *q == 'n');
    if (t - q != 1 || (base_bit(*q) == 0 && !ref_n)) {
        s->skip_not_snv += 1;
        return;
    }
    int bits = base_bit(*q);
    /* ALT: "." or single bases separated by commas */
    q = t + 1;
    t = memchr(q, '\t', (size_t) (end - q));
    if (t == NULL) t = end;
    if (!(t - q == 1 && *q == '.')) {
        const char *c = q;
        while (c < t) {
            int b = base_bit(*c);
            int alt_n = *c == 'N' || *c == 'n';
            if ((b == 0 && !alt_n) || (c + 1 < t && c[1] != ',')) {
                s->skip_not_snv += 1;
                return;
            }
            bits |= b;
            c += 2;
            if (c == t) {           /* a trailing comma */
                s->skip_not_snv += 1;
                return;
            }
        }
    }
    if (ref_n) bits = 15;
    if (bits == 0) { s->skip_not_snv += 1; return; }
    vcf_write(s, k, (int32_t) pos, (unsigned char) iupac_of_bits[bits],
              (uint32_t) rs);
}

static void carry_append(vcf_state *s, const char *p, size_t n)
{
    if (s->ncarry + n > s->capcarry) {
        size_t cap = s->capcarry ? s->capcarry : 4096;
        while (cap < s->ncarry + n) cap *= 2;
        char *c = (char *) realloc(s->carry, cap);
        if (c == NULL) vcf_fail(s, "NCBI VCF reader: out of memory%s", "");
        s->carry = c;
        s->capcarry = cap;
    }
    memcpy(s->carry + s->ncarry, p, n);
    s->ncarry += n;
}

/* Parse the lines in the raw vector 'chunk'; a trailing incomplete line is
 * kept for the next chunk. */
SEXP C_vcf_feed(SEXP xp, SEXP chunk)
{
    vcf_state *s = vcf_get(xp);
    if (TYPEOF(chunk) != RAWSXP)
        Rf_error("NCBI VCF reader: chunk must be raw");
    const char *p = (const char *) RAW(chunk);
    size_t n = (size_t) XLENGTH(chunk);
    const char *end = p + n;
    if (s->ncarry > 0) {
        const char *nl = memchr(p, '\n', n);
        if (nl == NULL) {
            carry_append(s, p, n);
            return R_NilValue;
        }
        carry_append(s, p, (size_t) (nl - p));
        vcf_line(s, s->carry, s->ncarry);
        s->ncarry = 0;
        p = nl + 1;
    }
    while (p < end) {
        const char *nl = memchr(p, '\n', (size_t) (end - p));
        if (nl == NULL) {
            carry_append(s, p, (size_t) (end - p));
            break;
        }
        vcf_line(s, p, (size_t) (nl - p));
        p = nl + 1;
    }
    if (s->rs_too_large > 0) {
        char num[64];
        snprintf(num, sizeof num, "%.0f", s->first_too_large);
        vcf_fail(s, "NCBI VCF reader: rs%s is above 4294967295 (2^32 - 1), "
                 "the largest rs number the store holds; no store written",
                 num);
    }
    return R_NilValue;
}

/* Parse the last line, close the files and return what was read: rows and
 * whether positions ascend, per sequence, and the counts of lines. */
SEXP C_vcf_finish(SEXP xp)
{
    vcf_state *s = vcf_get(xp);
    if (s->ncarry > 0) {
        vcf_line(s, s->carry, s->ncarry);
        s->ncarry = 0;
    }
    int failed = 0;
    for (int k = 0; k < s->nseq; k++)
        for (int j = 0; j < 3; j++)
            if (s->f[k][j] != NULL) {
                if (fclose(s->f[k][j]) != 0) failed = 1;
                s->f[k][j] = NULL;
            }
    s->closed = 1;
    if (failed)
        Rf_error("NCBI VCF reader: a write in %s failed (disk full?)", s->dir);
    if (s->rs_too_large > 0)
        Rf_error("NCBI VCF reader: rs%.0f is above 4294967295 (2^32 - 1), "
                 "the largest rs number the store holds; no store written",
                 s->first_too_large);
    SEXP ans = PROTECT(Rf_allocVector(VECSXP, 4));
    SEXP rows = PROTECT(Rf_allocVector(REALSXP, s->nseq));
    SEXP sorted = PROTECT(Rf_allocVector(LGLSXP, s->nseq));
    for (int k = 0; k < s->nseq; k++) {
        REAL(rows)[k] = s->rows[k];
        LOGICAL(sorted)[k] = !s->unsorted[k];
    }
    const char *cn[] = {"lines", "header_lines", "kept", "other_contig",
                        "not_snv", "no_rs_id", "malformed"};
    double cv[] = {s->lines, s->header, s->kept, s->skip_contig,
                   s->skip_not_snv, s->skip_no_rs, s->bad_line};
    SEXP counts = PROTECT(Rf_allocVector(REALSXP, 7));
    SEXP cnames = PROTECT(Rf_allocVector(STRSXP, 7));
    for (int i = 0; i < 7; i++) {
        REAL(counts)[i] = cv[i];
        SET_STRING_ELT(cnames, i, Rf_mkChar(cn[i]));
    }
    Rf_setAttrib(counts, R_NamesSymbol, cnames);
    SET_VECTOR_ELT(ans, 0, rows);
    SET_VECTOR_ELT(ans, 1, sorted);
    SET_VECTOR_ELT(ans, 2, counts);
    SET_VECTOR_ELT(ans, 3, Rf_ScalarReal(s->max_rs));
    SEXP nm = PROTECT(Rf_allocVector(STRSXP, 4));
    SET_STRING_ELT(nm, 0, Rf_mkChar("rows"));
    SET_STRING_ELT(nm, 1, Rf_mkChar("sorted"));
    SET_STRING_ELT(nm, 2, Rf_mkChar("counts"));
    SET_STRING_ELT(nm, 3, Rf_mkChar("max_rs"));
    Rf_setAttrib(ans, R_NamesSymbol, nm);
    UNPROTECT(6);
    return ans;
}

#ifndef _WIN32
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <unistd.h>

static const char *one_path(SEXP path)
{
    if (TYPEOF(path) != STRSXP || XLENGTH(path) != 1 ||
        STRING_ELT(path, 0) == NA_STRING)
        Rf_error("dbSNP store: path must be a single non-NA string");
    return CHAR(STRING_ELT(path, 0));
}

/* Build the rs -> row map ('size' int32 entries, 1-based rows, 0 for none)
 * at 'map_path' from the unsigned 32-bit rs numbers in 'rs_path'. A row
 * whose rs number a later row holds is not mapped; the 1-based numbers of
 * such rows are returned (double), ascending. */
SEXP C_store_map_from_file(SEXP map_path, SEXP rs_path, SEXP size)
{
    const char *mp = one_path(map_path);
    const char *rp = one_path(rs_path);
    double dsize = Rf_asReal(size);
    if (!(dsize >= 1) || dsize > 4294967296.0)
        Rf_error("dbSNP store: invalid map size");
    int rfd = open(rp, O_RDONLY);
    if (rfd < 0)
        Rf_error("dbSNP store: cannot open '%s': %s", rp, strerror(errno));
    struct stat st;
    if (fstat(rfd, &st) != 0 || st.st_size % 4 != 0) {
        close(rfd);
        Rf_error("dbSNP store: '%s' is not a file of 32-bit values", rp);
    }
    size_t nrow = (size_t) st.st_size / 4;
    if ((double) nrow >= 2147483647.0) {
        close(rfd);
        Rf_error("dbSNP store: more rows than an int32 row index holds");
    }
    const uint32_t *rs = NULL;
    if (nrow > 0) {
        void *a = mmap(NULL, (size_t) st.st_size, PROT_READ, MAP_SHARED, rfd, 0);
        if (a == MAP_FAILED) {
            int e = errno;
            close(rfd);
            Rf_error("dbSNP store: cannot map '%s': %s", rp, strerror(e));
        }
        rs = (const uint32_t *) a;
    }
    close(rfd);
    size_t nmap = (size_t) dsize, len = nmap * sizeof(int32_t);
    int fd = open(mp, O_RDWR | O_CREAT | O_TRUNC, 0644);
    if (fd < 0 || ftruncate(fd, (off_t) len) != 0) {
        int e = errno;
        if (fd >= 0) close(fd);
        if (rs) munmap((void *) rs, nrow * 4);
        Rf_error("dbSNP store: cannot create '%s': %s", mp, strerror(e));
    }
    void *b = mmap(NULL, len, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
    if (b == MAP_FAILED) {
        int e = errno;
        close(fd);
        if (rs) munmap((void *) rs, nrow * 4);
        Rf_error("dbSNP store: cannot map '%s': %s", mp, strerror(e));
    }
    close(fd);
    int32_t *map = (int32_t *) b;
    double *dup = NULL;
    size_t ndup = 0, capdup = 0;
    const char *why = NULL;
    for (size_t i = nrow; i-- > 0; ) {
        size_t r = rs[i];
        if ((double) r >= dsize) { why = "an rs number beyond the map"; break; }
        if (map[r] != 0) {
            if (ndup == capdup) {
                capdup = capdup ? 2 * capdup : 1024;
                double *d = (double *) realloc(dup, capdup * sizeof(double));
                if (d == NULL) { why = "out of memory"; break; }
                dup = d;
            }
            dup[ndup++] = (double) (i + 1);
            continue;
        }
        map[r] = (int32_t) (i + 1);
    }
    int ok = why == NULL && msync(b, len, MS_SYNC) == 0;
    munmap(b, len);
    if (rs) munmap((void *) rs, nrow * 4);
    if (why != NULL || !ok) {
        free(dup);
        Rf_error("dbSNP store: cannot build the rsID index (%s)",
                 why ? why : "a failed write");
    }
    SEXP ans = PROTECT(Rf_allocVector(REALSXP, (R_xlen_t) ndup));
    for (size_t k = 0; k < ndup; k++)      /* found last to first */
        REAL(ans)[k] = dup[ndup - 1 - k];
    free(dup);
    UNPROTECT(1);
    return ans;
}

/* Remove the rows 'drop' (1-based, ascending, double) from the files
 * 'paths' holding 'widths' bytes per row, in place. */
SEXP C_store_drop_rows(SEXP paths, SEXP widths, SEXP drop)
{
    if (TYPEOF(paths) != STRSXP || TYPEOF(widths) != INTSXP ||
        XLENGTH(paths) != XLENGTH(widths) || TYPEOF(drop) != REALSXP)
        Rf_error("dbSNP store: bad arguments to drop rows");
    R_xlen_t nd = XLENGTH(drop);
    const double *d = REAL(drop);
    for (R_xlen_t i = 1; i < nd; i++)
        if (!(d[i] > d[i - 1])) Rf_error("dbSNP store: rows to drop not ascending");
    for (R_xlen_t f = 0; f < XLENGTH(paths); f++) {
        const char *p = CHAR(STRING_ELT(paths, f));
        size_t w = (size_t) INTEGER(widths)[f];
        int fd = open(p, O_RDWR);
        struct stat st;
        if (fd < 0 || fstat(fd, &st) != 0) {
            if (fd >= 0) close(fd);
            Rf_error("dbSNP store: cannot open '%s'", p);
        }
        size_t len = (size_t) st.st_size, nrow = len / w;
        if (nd == 0 || len == 0) { close(fd); continue; }
        if (d[0] < 1 || d[nd - 1] > (double) nrow) {
            close(fd);
            Rf_error("dbSNP store: a row to drop is outside '%s'", p);
        }
        char *a = (char *) mmap(NULL, len, PROT_READ | PROT_WRITE, MAP_SHARED,
                                fd, 0);
        if (a == MAP_FAILED) {
            close(fd);
            Rf_error("dbSNP store: cannot map '%s'", p);
        }
        size_t out = 0, in = 0;           /* rows */
        for (R_xlen_t i = 0; i <= nd; i++) {
            size_t stop = i < nd ? (size_t) d[i] - 1 : nrow;
            if (stop > in) {
                if (out != in)
                    memmove(a + out * w, a + in * w, (stop - in) * w);
                out += stop - in;
            }
            in = stop + 1;
        }
        int ok = msync(a, len, MS_SYNC) == 0;
        munmap(a, len);
        ok = ok && ftruncate(fd, (off_t) (out * w)) == 0;
        close(fd);
        if (!ok) Rf_error("dbSNP store: cannot rewrite '%s'", p);
    }
    return R_NilValue;
}

#else /* _WIN32: prebuild_tables() stops before calling these. */

SEXP C_store_map_from_file(SEXP map_path, SEXP rs_path, SEXP size)
{
    Rf_error("dbSNP store: not available on Windows");
    return R_NilValue;
}
SEXP C_store_drop_rows(SEXP paths, SEXP widths, SEXP drop)
{
    Rf_error("dbSNP store: not available on Windows");
    return R_NilValue;
}

#endif
