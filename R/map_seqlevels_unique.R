#' Map seqlevels to a style once per distinct value
#'
#' Returns what \code{GenomeInfoDb::mapSeqlevels(seqnames, style)} returns,
#' but maps each distinct value once. \code{mapSeqlevels} scores each
#' candidate mapping by how many elements of \code{seqnames} it maps, so
#' the distinct values are mapped with \code{best.only = FALSE} and the
#' scores are recomputed weighted by each value's count before the best
#' mappings are kept, and the columns are named as \code{mapSeqlevels}
#' names them.
#'
#' @param seqnames Character vector of seqlevels.
#' @param style Seqlevels style to map to.
#' @return As \code{GenomeInfoDb::mapSeqlevels(seqnames, style)}.
#' @keywords internal
#' @noRd
map_seqlevels_unique <- function(seqnames, style) {
    if (!is.character(seqnames) || anyDuplicated(seqnames) == 0L)
        return(GenomeInfoDb::mapSeqlevels(seqnames, style = style))
    uniq <- unique(seqnames)
    pos <- match(seqnames, uniq)
    counts <- tabulate(pos, nbins = length(uniq))
    ans <- GenomeInfoDb::mapSeqlevels(uniq, style = style,
                                      best.only = FALSE, drop = FALSE)
    score <- as.vector((!is.na(ans)) %*% counts)
    keep <- score != 0
    if (any(keep))
        keep <- keep & (score == max(score))
    ans <- ans[keep, pos, drop = FALSE]
    # mapSeqlevels() names its columns through as.data.frame(), which
    # renames an empty name to V<column index>
    nms <- seqnames
    empty <- !nzchar(nms)
    if (any(empty))
        nms[empty] <- paste0("V", which(empty))
    colnames(ans) <- nms
    if (nrow(ans) == 1L)
        ans <- drop(ans)
    else rownames(ans) <- NULL
    ans
}
