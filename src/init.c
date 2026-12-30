#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

SEXP C_store_rs_to_row(SEXP path, SEXP ids);
SEXP C_store_int32_at(SEXP path, SEXP rows);
SEXP C_store_byte_at(SEXP path, SEXP rows);
SEXP C_store_build_map(SEXP path, SEXP tables, SEXP size);
SEXP C_store_uint32_at(SEXP path, SEXP rows, SEXP as_double);
SEXP C_store_pos_sorted(SEXP path, SEXP first, SEXP last);
SEXP C_store_overlap_rows(SEXP path, SEXP first, SEXP last, SEXP seq,
                          SEXP start, SEXP end);
SEXP C_store_write_u32(SEXP path, SEXP tables);
SEXP C_store_spot_check(SEXP pos_path, SEXP alleles_path, SEXP rs_path,
                        SEXP map_path, SEXP rows, SEXP sorted, SEXP codes);
SEXP C_raw_all_coded(SEXP x, SEXP codes);
SEXP C_snp_sort_key(SEXP x);
SEXP C_rs_tail_number(SEXP x, SEXP need_rs);
SEXP C_all_ascii(SEXP x);
SEXP C_snp_starts_rs(SEXP x);
SEXP C_twobit_bases(SEXP path, SEXP names, SEXP group, SEXP pos);
SEXP C_heap_headroom(SEXP bytes);
SEXP C_vcf_open(SEXP dir, SEXP accessions);
SEXP C_vcf_feed(SEXP xp, SEXP chunk);
SEXP C_vcf_finish(SEXP xp);
SEXP C_store_map_from_file(SEXP map_path, SEXP rs_path, SEXP size);
SEXP C_store_drop_rows(SEXP paths, SEXP widths, SEXP drop);

static const R_CallMethodDef call_methods[] = {
    {"C_store_rs_to_row", (DL_FUNC) &C_store_rs_to_row, 2},
    {"C_store_int32_at", (DL_FUNC) &C_store_int32_at, 2},
    {"C_store_byte_at", (DL_FUNC) &C_store_byte_at, 2},
    {"C_store_build_map", (DL_FUNC) &C_store_build_map, 3},
    {"C_store_uint32_at", (DL_FUNC) &C_store_uint32_at, 3},
    {"C_store_pos_sorted", (DL_FUNC) &C_store_pos_sorted, 3},
    {"C_store_overlap_rows", (DL_FUNC) &C_store_overlap_rows, 6},
    {"C_store_write_u32", (DL_FUNC) &C_store_write_u32, 2},
    {"C_store_spot_check", (DL_FUNC) &C_store_spot_check, 7},
    {"C_raw_all_coded", (DL_FUNC) &C_raw_all_coded, 2},
    {"C_snp_sort_key", (DL_FUNC) &C_snp_sort_key, 1},
    {"C_rs_tail_number", (DL_FUNC) &C_rs_tail_number, 2},
    {"C_all_ascii", (DL_FUNC) &C_all_ascii, 1},
    {"C_snp_starts_rs", (DL_FUNC) &C_snp_starts_rs, 1},
    {"C_twobit_bases", (DL_FUNC) &C_twobit_bases, 4},
    {"C_heap_headroom", (DL_FUNC) &C_heap_headroom, 1},
    {"C_vcf_open", (DL_FUNC) &C_vcf_open, 2},
    {"C_vcf_feed", (DL_FUNC) &C_vcf_feed, 2},
    {"C_vcf_finish", (DL_FUNC) &C_vcf_finish, 1},
    {"C_store_map_from_file", (DL_FUNC) &C_store_map_from_file, 3},
    {"C_store_drop_rows", (DL_FUNC) &C_store_drop_rows, 3},
    {NULL, NULL, 0}
};

void R_init_MungeSumstats(DllInfo *dll)
{
    R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
