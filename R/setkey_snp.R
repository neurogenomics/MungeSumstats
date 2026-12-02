#' Set a key led by SNP, sorting rsIDs on a numeric key
#'
#' Does what \code{data.table::setkeyv(x, cols)} does when \code{cols[1]} is
#' \code{"SNP"}: the same row order, the same \code{sorted} attribute, and
#' the index cleared exactly when the rows move. When every SNP is "rs"
#' followed by 1 to 14 digits, the rows are ordered on a numeric key in the
#' byte order of the ids (see \code{src/snp_key.c}) instead of on the
#' strings, which is much faster on a million ids. Both sorts are stable,
#' and ties on SNP are broken by the remaining \code{cols} as setkeyv does.
#' Any other SNP column (NA, other shapes, a table that cannot take a
#' column by reference) is keyed by \code{data.table::setkeyv} itself.
#'
#' @param x data.table, modified by reference.
#' @param cols the key columns, \code{"SNP"} first.
#' @return x, invisibly.
#' @keywords internal
#' @importFrom data.table setkeyv setorderv set setattr key truelength
#' @importFrom data.table getNumericRounding
setkey_snp <- function(x, cols = "SNP") {
    stopifnot(identical(cols[1], "SNP"))
    if (!data.table::is.data.table(x) ||
        !all(cols %in% names(x)) ||
        identical(utils::head(data.table::key(x), length(cols)), cols) ||
        nrow(x) < 2L ||
        data.table::truelength(x) <= length(x) ||
        data.table::getNumericRounding() != 0L) {
        data.table::setkeyv(x, cols)
        return(invisible(x))
    }
    snp_key <- .Call(C_snp_sort_key, x[["SNP"]])
    if (is.null(snp_key)) {
        data.table::setkeyv(x, cols)
        return(invisible(x))
    }
    tmp <- ".snp_sort_key"
    while (tmp %in% names(x)) tmp <- paste0(tmp, "_")
    ncol0 <- length(x)
    data.table::set(x, j = tmp, value = snp_key)
    if (length(x) != ncol0 + 1L || !identical(names(x)[ncol0 + 1L], tmp)) {
        # the column did not land by reference: leave x to setkeyv
        if (tmp %in% names(x)) data.table::set(x, j = tmp, value = NULL)
        data.table::setkeyv(x, cols)
        return(invisible(x))
    }
    # stable, and clears the index (and the old key) only when rows move,
    # as setkeyv does
    data.table::setorderv(x, c(tmp, cols[-1L]))
    data.table::set(x, j = tmp, value = NULL)
    data.table::setattr(x, "sorted", cols)
    invisible(x)
}
