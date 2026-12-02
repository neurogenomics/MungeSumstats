#' Which SNP ids are numeric from their third character on
#'
#' The same logical vector as
#' \code{!is.na(suppressMessages(as.numeric(stringr::str_sub(snps, 3))))},
#' without building a substring per id: ids whose characters from the third
#' on are 1 to 15 decimal digits are decided in one C pass
#' (\code{src/rs_ids.c}); every other id (NA, an empty tail, signs,
#' exponents, spaces, non-ASCII) goes through that R expression, element by
#' element.
#' @param snps Character vector of SNP ids.
#' @return Logical vector, one per id.
#' @keywords internal
#' @noRd
snp_tail_is_numeric <- function(snps) {
    if (!is.character(snps)) {
        return(!is.na(suppressMessages(as.numeric(
            stringr::str_sub(string = snps, start = 3, end = -1L)))))
    }
    ok <- !is.na(.Call(C_rs_tail_number, snps, FALSE))
    rest <- which(!ok)
    if (length(rest)) {
        ok[rest] <- !is.na(suppressMessages(as.numeric(
            stringr::str_sub(string = snps[rest], start = 3, end = -1L))))
    }
    ok
}

#' The rs numbers of SNP ids, as BSgenome's ids2rowids gives them
#'
#' When every id is "rs" followed by 1 to 15 decimal digits, the numbers are
#' read in one C pass (the same doubles: a 15-digit decimal is exact in a
#' double); any other vector goes to \code{ids2rowids} itself, so its
#' results and errors are unchanged.
#' @param ids Character or numeric SNP ids.
#' @param ids2rowids BSgenome's internal ids2rowids.
#' @return Double vector of rs numbers.
#' @keywords internal
#' @noRd
rs_ids_to_numbers <- function(ids, ids2rowids) {
    if (is.character(ids) && length(ids) > 0L) {
        num <- .Call(C_rs_tail_number, ids, TRUE)
        if (!anyNA(num)) return(num)
    }
    ids2rowids(ids)
}
