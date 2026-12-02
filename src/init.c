#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

SEXP C_store_rs_to_row(SEXP path, SEXP ids);
SEXP C_store_int32_at(SEXP path, SEXP rows);
SEXP C_store_byte_at(SEXP path, SEXP rows);
SEXP C_store_build_map(SEXP path, SEXP tables, SEXP size);

static const R_CallMethodDef call_methods[] = {
    {"C_store_rs_to_row", (DL_FUNC) &C_store_rs_to_row, 2},
    {"C_store_int32_at", (DL_FUNC) &C_store_int32_at, 2},
    {"C_store_byte_at", (DL_FUNC) &C_store_byte_at, 2},
    {"C_store_build_map", (DL_FUNC) &C_store_build_map, 3},
    {NULL, NULL, 0}
};

void R_init_MungeSumstats(DllInfo *dll)
{
    R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
