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
    is_rs <- snp_starts_rs_ascii(snps)
    if (is.null(is_rs)) grepl("^rs", snps) else is_rs
}

#' Which SNP ids start with "rs", for all-ASCII character ids only
#'
#' \code{startsWith(snps, "rs")} with NA as FALSE, in one C pass that also
#' checks that every id is ASCII (\code{src/rs_ids.c}). \code{NULL} when
#' \code{snps} is not character or some id is not ASCII: grepl converts
#' such ids, warns on those not valid in their encoding and finds no match
#' in them, which startsWith does not, so the caller takes grepl.
#' @param snps Vector of SNP ids.
#' @return Logical vector, one per id, or \code{NULL}.
#' @keywords internal
#' @noRd
snp_starts_rs_ascii <- function(snps) {
    if (!is.character(snps)) return(NULL)
    .Call(C_snp_starts_rs, snps)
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
#'
#' Plain rsIDs ("rs" and digits, \code{not_plain_rs_rows}) are always
#' ASCII, so a caller that has those rows can pass \code{snps[rows]}.
#' @param snps Character vector of SNP ids.
#' @return TRUE or FALSE.
#' @keywords internal
#' @noRd
snp_ids_ascii <- function(snps) {
    .Call(C_all_ascii, snps)
}
