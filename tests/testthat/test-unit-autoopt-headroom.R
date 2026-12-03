# heap_headroom(): a reservation the system refuses is caught and the call
# goes on without headroom; option MungeSumstats.heap_headroom_max_bytes caps
# the reservation. No test here needs large memory: refusals are made by a
# mocked allocator, or by a child R process under `ulimit -v` (Linux only).

test_that("a refused reservation is caught and a smaller one tried", {
    skip_on_os("windows")
    withr::local_options(MungeSumstats.heap_headroom_max_bytes = NULL)
    asked <- numeric()
    testthat::local_mocked_bindings(
        heap_headroom_alloc = function(bytes) {
            asked <<- c(asked, bytes)
            if (bytes > 1e6) {
                stop("cannot allocate vector of size 1.5 Mb")
            }
            raw(bytes)
        },
        .package = "MungeSumstats"
    )
    # 1000 rows x 2 columns x 8 bytes = 16,000 bytes; k = 96, then 48
    df <- data.frame(a = numeric(1000), b = numeric(1000))
    buf <- MungeSumstats:::heap_headroom(df)
    expect_identical(asked, c(96, 48) * 16000)
    expect_identical(length(buf), as.integer(48 * 16000))
})

test_that("every size refused gives NULL, not an error", {
    skip_on_os("windows")
    withr::local_options(MungeSumstats.heap_headroom_max_bytes = NULL)
    asked <- numeric()
    testthat::local_mocked_bindings(
        heap_headroom_alloc = function(bytes) {
            asked <<- c(asked, bytes)
            stop("cannot allocate vector of size 1.5 Mb")
        },
        .package = "MungeSumstats"
    )
    df <- data.frame(a = numeric(1000), b = numeric(1000))
    expect_null(MungeSumstats:::heap_headroom(df))
    # 96 and 48 times the input; 24 is under k_min = 32 and is not tried
    expect_identical(asked, c(96, 48) * 16000)
})

test_that("the option caps the reservation, refused or not", {
    skip_on_os("windows")
    df <- data.frame(a = numeric(1000), b = numeric(1000))
    asked <- numeric()
    testthat::local_mocked_bindings(
        heap_headroom_alloc = function(bytes) {
            asked <<- c(asked, bytes)
            if (bytes > 4000) stop("cannot allocate vector of size 5 Kb")
            raw(bytes)
        },
        .package = "MungeSumstats"
    )
    # Cap under 96 x the input: the cap is asked for, once (halving 96 to
    # 48 still asks for the capped size, which is not asked twice)
    withr::local_options(MungeSumstats.heap_headroom_max_bytes = 5000)
    expect_null(MungeSumstats:::heap_headroom(df))
    expect_identical(asked, 5000)
    asked <- numeric()
    withr::local_options(MungeSumstats.heap_headroom_max_bytes = 3000)
    expect_identical(length(MungeSumstats:::heap_headroom(df)), 3000L)
    expect_identical(asked, 3000)
    # Cap over 96 x the input: no effect
    asked <- numeric()
    withr::local_options(MungeSumstats.heap_headroom_max_bytes = 1e12)
    expect_null(MungeSumstats:::heap_headroom(df))
    expect_identical(asked, c(96, 48) * 16000)
})

test_that("format_sumstats gives the same result when the headroom is refused", {
    skip_on_os("windows")
    withr::local_options(MungeSumstats.heap_headroom_max_bytes = NULL)
    ss <- unit_sumstats()
    base <- unit_format(data.table::copy(ss))
    n_refused <- 0L
    testthat::local_mocked_bindings(
        heap_headroom_alloc = function(bytes) {
            n_refused <<- n_refused + 1L
            stop("cannot allocate vector of size 1.5 Mb")
        },
        .package = "MungeSumstats"
    )
    refused <- unit_format(data.table::copy(ss))
    expect_true(n_refused > 0L)
    expect_identical(refused, base)
})

test_that("a reservation refused by the system (ulimit -v) is harmless", {
    skip_if_not(identical(Sys.info()[["sysname"]], "Linux"),
                "ulimit -v is enforced on Linux only")
    dll <- getLoadedDLLs()[["MungeSumstats"]][["path"]]
    skip_if(is.null(dll) || !file.exists(dll), "no compiled MungeSumstats")
    d <- unit_tempdir()
    f <- MungeSumstats:::heap_headroom
    environment(f) <- globalenv()
    saveRDS(f, file.path(d, "f.rds"))
    child <- file.path(d, "child.R")
    writeLines(c(
        "a <- commandArgs(TRUE)",
        "vm <- function() {",
        "    s <- readLines('/proc/self/status')",
        "    as.numeric(gsub('\\\\D', '', s[startsWith(s, 'VmSize:')])) * 1024",
        "}",
        "dll <- dyn.load(a[1])",
        "C_heap_headroom <- getNativeSymbolInfo('C_heap_headroom', dll)",
        "heap_headroom_max_bytes_default <- Inf",
        "heap_headroom_alloc <- function(bytes) .Call(C_heap_headroom, bytes)",
        "heap_headroom <- readRDS(a[2])",
        "environment(heap_headroom) <- globalenv()",
        # 1e7 rows x 1 column: 8e7 bytes, so 7.68e9 and 3.84e9 are asked
        "df <- structure(list(a = numeric(0)), row.names = c(NA, -1e7L),",
        "                class = 'data.frame')",
        "invisible(gc()); trig0 <- gc()[2, 3]; vm0 <- vm()",
        "direct <- tryCatch({.Call(C_heap_headroom, 96 * 8e7); 'allocated'},",
        "                   error = conditionMessage)",
        "room <- heap_headroom(df)",
        "invisible(gc()); trig1 <- gc()[2, 3]; vm1 <- vm()",
        "x <- numeric(1e6); x[] <- 1",
        "cat('direct=', direct, '\\n', sep = '')",
        "cat('room_null=', is.null(room), '\\n', sep = '')",
        "cat('vm_growth=', vm1 - vm0, '\\n', sep = '')",
        "cat('trigger_growth=', trig1 - trig0, '\\n', sep = '')",
        "cat('after=', sum(x), '\\n', sep = '')"
    ), child)
    rscript <- file.path(R.home("bin"), "Rscript")
    # 2 GiB of address space: R starts, the 7.68 GB and 3.84 GB blocks are
    # refused by the system
    cmd <- sprintf("ulimit -v 2097152 && exec %s --vanilla %s %s %s",
                   shQuote(rscript), shQuote(child), shQuote(dll),
                   shQuote(file.path(d, "f.rds")))
    out <- suppressWarnings(system2(
        "sh", c("-c", shQuote(cmd)), stdout = TRUE, stderr = TRUE,
        env = c("OPENBLAS_NUM_THREADS=1", "OMP_NUM_THREADS=1")))
    val <- function(k) {
        line <- grep(paste0("^", k, "="), out, value = TRUE)
        if (length(line) != 1L) return(NA_character_)
        sub(paste0("^", k, "="), "", line)
    }
    expect_match(val("direct"), "cannot allocate vector of size",
                 info = paste(out, collapse = "\n"))
    expect_identical(val("room_null"), "TRUE")
    # nothing is left allocated: the address space and R's vector-heap
    # trigger are where they were before the refused reservations
    expect_lt(as.numeric(val("vm_growth")), 64 * 1024^2)
    expect_identical(as.numeric(val("trigger_growth")), 0)
    expect_identical(val("after"), "1e+06")
})
