#' Kept rows of a table followed by the rows of another, with one copy
#'
#' Gives what \code{data.table::rbindlist(list(dt[keep], tail))} gives, but
#' copies \code{dt}'s kept rows once: it subsets them together with
#' \code{nrow(tail)} empty rows and fills those with \code{tail}'s columns,
#' where the subset and then \code{rbindlist} would each copy them. Taken
#' only when both tables have the same column names in the same order and
#' every column is a plain atomic vector (no attributes: no factor, no
#' class, no names) of the same type in both, so no column is coerced;
#' otherwise it calls \code{rbindlist} as before. The key and indices a
#' subset may keep are cleared, as \code{rbindlist} returns none.
#' @param dt A data.table.
#' @param keep A logical vector, one value per row of \code{dt}.
#' @param tail A data.table to append.
#' @return A new data.table.
#' @keywords internal
#' @noRd
bind_kept_rows <- function(dt, keep, tail) {
    plain <- function(x) is.atomic(x) && is.null(attributes(x))
    if (!(is.logical(keep) && length(keep) == nrow(dt) &&
          !anyNA(keep) && length(dt) > 0L &&
          identical(names(dt), names(tail)) &&
          all(vapply(dt, plain, logical(1))) &&
          all(vapply(tail, plain, logical(1))) &&
          identical(vapply(dt, typeof, character(1)),
                    vapply(tail, typeof, character(1))))) {
        return(data.table::rbindlist(list(dt[keep], tail)))
    }
    n_tail <- nrow(tail)
    kept <- which(keep)
    rows_in <- c(kept, rep(NA_integer_, n_tail))
    # (a single symbol as i is evaluated in this frame, not among columns)
    out <- dt[rows_in]
    data.table::setattr(out, "sorted", NULL)
    data.table::setattr(out, "index", NULL)
    if (n_tail > 0L) {
        rows <- length(kept) + seq_len(n_tail)
        for (j in seq_along(out)) {
            data.table::set(out, i = rows, j = j, value = tail[[j]])
        }
    }
    out
}
