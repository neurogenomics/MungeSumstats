# The cap on heap_headroom()'s block when option
# MungeSumstats.heap_headroom_max_bytes is not set: Inf, no cap (the block is
# never written, so it takes address space, not memory). A finite number of
# bytes here (2 * 1024^3 for 2 GiB) caps every call that does not set the
# option.
heap_headroom_max_bytes_default <- Inf

#' Room on R's vector heap for one call
#'
#' A raw vector of \code{k} times the input's size in doubles
#' (rows x columns x 8 bytes; the file's size in bytes for a path), made in C
#' (\code{src/heap_headroom.c}) and never written. R allocates a large vector
#' with one \code{malloc} and does not clear it, so on Linux and macOS its
#' pages are never touched and resident memory does not grow; while the
#' caller keeps it, R sets its vector-heap trigger with it counted as alive,
#' so the many table copies of one call fall between fewer collections.
#' The size is capped at option \code{MungeSumstats.heap_headroom_max_bytes}
#' when it is set (no cap by default, \code{heap_headroom_max_bytes_default};
#' a non-numeric or sub-byte value reserves nothing).
#' A size above half of \code{mem.maxVSize()}, or one the system refuses,
#' is halved until it fits or falls below \code{k_min} times the input's
#' size. Returns \code{NULL} (nothing reserved) on Windows or when no size
#' down to that floor fits; the call then goes on without headroom, with the
#' same outputs. A refused size leaves nothing behind: R's allocator either
#' returns the whole block or signals "cannot allocate vector of size ..."
#' with nothing allocated and its vector-heap limit restored, and that error
#' is caught here.
#' @param path The \code{path} argument of \code{format_sumstats}.
#' @param k Multiple of the input's size to reserve.
#' @param k_min Smallest multiple tried when a larger one is refused.
#' @return A raw vector to hold until the call returns, or \code{NULL}.
#' @keywords internal
#' @noRd
heap_headroom <- function(path, k = 96, k_min = 32) {
    if (.Platform$OS.type != "unix") return(NULL)
    max_bytes <- getOption("MungeSumstats.heap_headroom_max_bytes",
                           heap_headroom_max_bytes_default)
    if (!is.numeric(max_bytes) || length(max_bytes) != 1L ||
        is.na(max_bytes) || max_bytes < 1) return(NULL)
    size <- if (is.data.frame(path)) {
        as.double(nrow(path)) * length(path) * 8
    } else if (is.character(path) && length(path) == 1L &&
               !is.na(path) && file.exists(path)) {
        as.double(file.size(path))
    } else {
        NA_real_
    }
    if (is.na(size) || size * k_min < 1) return(NULL)
    vsize_limit <- if (exists("mem.maxVSize", baseenv(), inherits = FALSE)) {
        mem.maxVSize() * 1048576 / 2
    } else {
        Inf
    }
    tried <- NA_real_
    while (k >= k_min) {
        bytes <- min(k * size, as.double(max_bytes))
        if (bytes >= 1 && bytes < vsize_limit &&
            !identical(bytes, tried)) {
            tried <- bytes
            room <- tryCatch(heap_headroom_alloc(bytes),
                             error = function(e) NULL)
            if (!is.null(room)) return(room)
        }
        k <- k / 2
    }
    NULL
}

#' Allocate heap_headroom()'s block (one call into C). A separate function so
#' that a test can make the system's refusal happen without large memory.
#' @param bytes Size of the block in bytes.
#' @return A raw vector of \code{bytes} bytes, never written.
#' @keywords internal
#' @noRd
heap_headroom_alloc <- function(bytes) .Call(C_heap_headroom, bytes)
