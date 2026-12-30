#include <R.h>
#include <Rinternals.h>

/* A raw vector of `bytes` bytes that is never written. R allocates a large
 * vector with one malloc and does not clear it, so on Linux and macOS its
 * pages are never touched and the process's resident memory does not grow;
 * while it is alive it counts towards R's vector heap, so the collector
 * sets its next trigger with that much more room. */
SEXP C_heap_headroom(SEXP bytes)
{
    double b = asReal(bytes);
    if (!R_FINITE(b) || b < 1) error("bytes must be a positive number");
    return allocVector(RAWSXP, (R_xlen_t) b);
}
