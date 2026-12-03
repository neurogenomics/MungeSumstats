#' Apply an elementwise string function to the distinct values only
#'
#' \code{f(x)} for an elementwise \code{f} (\code{gsub}, \code{toupper},
#' \code{tolower} and compositions of them), computed on \code{unique(x)} and
#' expanded with \code{match}: a column such as CHR or an allele holds a few
#' dozen distinct values over a million rows. Only a plain character vector
#' (no attributes) takes this path; anything else gets \code{f(x)} as
#' before.
#' @param x Vector the function is applied to.
#' @param f Elementwise function of one argument.
#' @return \code{f(x)}.
#' @keywords internal
#' @noRd
map_distinct <- function(x, f) {
    if (!is.character(x) || !is.null(attributes(x))) {
        return(f(x))
    }
    u <- unique(x)
    f(u)[match(x, u)]
}

#' Which SNP ids start with "rs"
#'
#' The same as \code{grepl("^rs", snps)}: NA is FALSE.
#' @param snps Vector of SNP ids.
#' @return Logical vector, one per id.
#' @keywords internal
#' @noRd
snp_starts_rs <- function(snps) {
    if (!is.character(snps)) {
        return(grepl("^rs", snps))
    }
    is_rs <- startsWith(snps, "rs")
    is_rs[is.na(is_rs)] <- FALSE
    is_rs
}
