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
#' The same as \code{grepl("^rs", snps)}: NA is FALSE. Ids that are not
#' all ASCII go through that grepl, with its warnings.
#' @param snps Vector of SNP ids.
#' @return Logical vector, one per id.
#' @keywords internal
#' @noRd
snp_starts_rs <- function(snps) {
    # grepl converts non-ASCII ids, warns on those not valid in their
    # encoding and finds no match in them; startsWith does neither
    if (!is.character(snps) || !snp_ids_ascii(snps)) {
        return(grepl("^rs", snps))
    }
    is_rs <- startsWith(snps, "rs")
    is_rs[is.na(is_rs)] <- FALSE
    is_rs
}

#' Which SNP ids are in a table of ids
#'
#' \code{x \%chin\% table} when both are character vectors, and
#' \code{x \%in\% table} otherwise (ids read as numbers, say), which
#' compares them as text, as a keyed data.table join on SNP did.
#' @param x,table Vectors of SNP ids.
#' @return Logical vector, one per element of \code{x}.
#' @keywords internal
#' @noRd
snp_in <- function(x, table) {
    if (is.character(x) && is.character(table)) {
        return(x %chin% table)
    }
    x %in% table
}

#' Whether every SNP id is ASCII (or NA)
#' @param snps Character vector of SNP ids.
#' @return TRUE or FALSE.
#' @keywords internal
#' @noRd
snp_ids_ascii <- function(snps) {
    .Call(C_all_ascii, snps)
}
