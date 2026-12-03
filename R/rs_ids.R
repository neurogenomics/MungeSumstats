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

#' Positions of the SNP ids that are not plain rsIDs
#'
#' A plain rsID is "rs" followed by 1 to 15 decimal digits (decided in one C
#' pass, \code{src/rs_ids.c}): it holds no punctuation, space, ":", "-" or
#' "_", and its only "rs" is its first two characters. Every other id (NA,
#' other shapes, bytes-encoded) is listed.
#' @param snps SNP ids.
#' @return Integer positions, or NULL when \code{snps} is not character.
#' @keywords internal
#' @noRd
not_plain_rs_rows <- function(snps) {
    if (!is.character(snps)) return(NULL)
    which(is.na(.Call(C_rs_tail_number, snps, TRUE)))
}

#' grepl over the ids that are not plain rsIDs only
#'
#' The same logical vector as \code{grepl(pattern, snps, fixed = fixed)} for
#' a pattern no plain rsID can match (one that needs punctuation, a space,
#' or an "rs" after the first character): plain ids are FALSE without
#' being searched. Plain ids are ASCII, so leaving them out does not change
#' how grepl treats the encodings of the others. When some id is not ASCII,
#' every id is searched with the pattern as a regular expression, as
#' \code{grep} searched them, so that its warnings come as they did.
#' @param pattern Pattern for grepl.
#' @param snps SNP ids.
#' @param rows not_plain_rs_rows(snps); NULL searches every id.
#' @param fixed Passed to grepl.
#' @return Logical vector, one per id.
#' @keywords internal
#' @noRd
grepl_not_plain_rs <- function(pattern, snps, rows, fixed = FALSE) {
    if (is.null(rows)) return(grepl(pattern, snps, fixed = fixed))
    # ids that are not all ASCII: every id through the regex, as grep() did,
    # with its warnings on ids not valid in their encoding (the fixed
    # patterns used here hold no regex metacharacter, so they match alike)
    # (plain rsIDs are ASCII, so only the other rows need the test)
    if (!snp_ids_ascii(snps[rows])) return(grepl(pattern, snps))
    out <- logical(length(snps))
    if (length(rows)) {
        out[rows] <- grepl(pattern, snps[rows], fixed = fixed)
    }
    out
}
