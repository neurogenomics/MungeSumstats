# data.table::setDT(data.frame(gpos)), with the alt_alleles list column (one
# character vector per SNP when the GPos is converted as it is) built from
# one vector per distinct (alleles_as_ambig, ref_allele) pair: alt_alleles
# is a function of that pair, so the column holds the same values, but its
# cells point at a few dozen vectors instead of one fresh vector per SNP,
# which every later full garbage collection would mark. The pairing is
# checked against the column itself; any GPos where it does not hold, or
# without those columns, is converted as before.
#' @noRd
gpos_to_dt <- function(gpos) {
    mc <- S4Vectors::mcols(gpos)
    alt <- mc$alt_alleles
    amb <- mc$alleles_as_ambig
    ref <- mc$ref_allele
    j <- match("alt_alleles", names(mc))
    if (length(gpos) == 0L || !methods::is(alt, "CharacterList") ||
        !is.null(names(alt)) || !is.character(amb) || !is.character(ref) ||
        sum(names(mc) == "alt_alleles") != 1L)
        return(data.table::setDT(data.frame(gpos)))
    a <- data.table::chmatch(amb, unique(amb))
    r <- data.table::chmatch(ref, unique(ref))
    key <- (a - 1) * (max(r) + 1) + r
    first <- which(!duplicated(key))
    idx <- match(key, key[first])
    shared <- as.list(alt[first])
    names(shared) <- NULL
    if (!identical(S4Vectors::elementNROWS(alt),
                   lengths(shared, use.names = FALSE)[idx]) ||
        !identical(unlist(alt, use.names = FALSE),
                   unlist(shared[idx], use.names = FALSE)))
        return(data.table::setDT(data.frame(gpos)))
    S4Vectors::mcols(gpos)$alt_alleles <- NULL
    dt <- data.table::setDT(data.frame(gpos))
    # the column goes where the conversion puts it: after the ranges'
    # columns and the metadata columns before it
    before <- ncol(dt) - (ncol(mc) - 1L) + (j - 1L)
    data.table::set(dt, j = "alt_alleles", value = shared[idx])
    data.table::setcolorder(dt, append(names(dt)[-ncol(dt)], "alt_alleles",
                                       after = before))
    dt
}
