#' Room on R's vector heap for one call
#'
#' A raw vector of \code{k} times the input's size in doubles
#' (rows x columns x 8 bytes; the file's size in bytes for a path), made in C
#' (\code{src/heap_headroom.c}) and never written. R allocates a large vector
#' with one \code{malloc} and does not clear it, so on Linux and macOS its
#' pages are never touched and resident memory does not grow; while the
#' caller keeps it, R sets its vector-heap trigger with it counted as alive,
#' so the many table copies of one call fall between fewer collections.
#' Returns \code{NULL} (nothing reserved) on Windows, for a size above
#' \code{mem.maxVSize()} or one the system refuses.
#' @param path The \code{path} argument of \code{format_sumstats}.
#' @param k Multiple of the input's size to reserve.
#' @return A raw vector to hold until the call returns, or \code{NULL}.
#' @keywords internal
#' @noRd
heap_headroom <- function(path, k = 32) {
    if (.Platform$OS.type != "unix") return(NULL)
    size <- if (is.data.frame(path)) {
        as.double(nrow(path)) * length(path) * 8
    } else if (is.character(path) && length(path) == 1L &&
               !is.na(path) && file.exists(path)) {
        as.double(file.size(path))
    } else {
        NA_real_
    }
    bytes <- k * size
    if (is.na(bytes) || bytes < 1) return(NULL)
    if (exists("mem.maxVSize", baseenv(), inherits = FALSE) &&
        bytes >= mem.maxVSize() * 1048576 / 2) return(NULL)
    tryCatch(.Call(C_heap_headroom, bytes), error = function(e) NULL)
}
