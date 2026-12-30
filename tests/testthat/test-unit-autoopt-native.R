# Unit tests for the native C helpers and optimization fast paths added in
# autoopt/43 (snp_key, rs_ids, twobit, dbsnp_store, heap_headroom,
# check_dup_row, bind_kept_rows, map_distinct).

test_that("setkey_snp matches data.table::setkeyv on tricky rsIDs and ties", {
    snps <- c("rs100", "rs10", "rs1", "rs01", "rs001", "rs00", "rs0",
              "rs101", "rs9", "rs99999999999999", "rs10")
    dt1 <- data.table::data.table(SNP = snps, BP = seq_along(snps))
    dt2 <- data.table::copy(dt1)
    MungeSumstats:::setkey_snp(dt1, c("SNP", "BP"))
    data.table::setkeyv(dt2, c("SNP", "BP"))
    expect_identical(dt1, dt2)
    expect_identical(data.table::key(dt1), c("SNP", "BP"))

    # 15-digit rsID, NA, and non-rsID fall back cleanly to setkeyv
    mixed <- c("rs123456789012345", NA_character_, "chr1:100", "rs2", "rs10")
    dt3 <- data.table::data.table(SNP = mixed, BP = seq_along(mixed))
    dt4 <- data.table::copy(dt3)
    MungeSumstats:::setkey_snp(dt3, "SNP")
    data.table::setkeyv(dt4, "SNP")
    expect_identical(dt3, dt4)
})

test_that("rs_ids C parser matches R substring numeric check on edge cases", {
    snps <- c("rs1", "rs00042", "rs123456789012345", "rs1234567890123456",
              "rs1e5", "rs-5", "rs 5", "xx123", "rs", "", NA_character_,
              "rs123_4", "rs123:rs456")
    expected <- !is.na(suppressWarnings(suppressMessages(
        as.numeric(stringr::str_sub(snps, 3, -1L)))))
    expect_identical(
        suppressWarnings(MungeSumstats:::snp_tail_is_numeric(snps)),
        expected
    )
    not_plain <- MungeSumstats:::not_plain_rs_rows(snps)
    expect_identical(
        MungeSumstats:::grepl_not_plain_rs("_", snps, not_plain, fixed = TRUE),
        grepl("_", snps, fixed = TRUE)
    )
    expect_identical(
        MungeSumstats:::grepl_not_plain_rs(":", snps, not_plain, fixed = TRUE),
        grepl(":", snps, fixed = TRUE)
    )
})

test_that("C_twobit_bases decodes bases and N-blocks across v0 and v1 files", {
    write_minimal_2bit <- function(path, version = 0L) {
        con <- file(path, "wb")
        on.exit(close(con), add = TRUE)
        # Signature 0x1A412743 (little-endian), version, seqCount=1, reserved=0
        writeBin(as.integer(c(0x1A412743L, version, 1L, 0L)), con, size = 4L,
                 endian = "little")
        # Index: 1 sequence named "chr1" (len=4)
        # Header = 16 bytes; index = 1 + 4 + (4 or 8) = 9 or 13 bytes
        off <- 16L + 1L + 4L + if (version == 1L) 8L else 4L
        writeBin(as.raw(4L), con)
        writeBin(charToRaw("chr1"), con)
        if (version == 1L) {
            writeBin(as.integer(c(off, 0L)), con, size = 4L, endian = "little")
        } else {
            writeBin(as.integer(off), con, size = 4L, endian = "little")
        }
        # Sequence "chr1": length 8, bases A C G T N N C A
        # Packed 2-bit (T=0, C=1, A=2, G=3):
        # byte 0: A(2) C(1) G(3) T(0) -> (2<<6)|(1<<4)|(3<<2)|0 = 0x9C
        # byte 1: T(0) T(0) C(1) A(2) -> (0<<6)|(0<<4)|(1<<2)|2 = 0x06
        # N-block: 1 block at 0-based start=4, size=2 (covers positions 5,6)
        # Mask blocks: 0; reserved: 0
        writeBin(as.integer(c(8L, 1L, 4L, 2L, 0L, 0L)), con, size = 4L,
                 endian = "little")
        writeBin(as.raw(c(0x9CL, 0x06L)), con)
    }

    d <- unit_tempdir()
    for (ver in c(0L, 1L)) {
        p <- file.path(d, paste0("test_v", ver, ".2bit"))
        write_minimal_2bit(p, version = ver)
        res <- .Call(MungeSumstats:::C_twobit_bases, p, "chr1",
                     rep(1L, 8L), 1:8)
        # A=1, C=2, G=3, T=4, N=5
        expect_identical(res, c(1L, 2L, 3L, 4L, 5L, 5L, 2L, 1L))
        # Out-of-bounds position falls back to NULL
        expect_null(.Call(MungeSumstats:::C_twobit_bases, p, "chr1", 1L, 9L))
        # Missing sequence falls back to NULL
        expect_null(.Call(MungeSumstats:::C_twobit_bases, p, "chr2", 1L, 1L))
    }
    expect_null(.Call(MungeSumstats:::C_twobit_bases, NA_character_,
                      "chr1", 1L, 1L))
})

test_that("dbsnp_store C routines build, query, overlap, and validate paths", {
    skip_on_os("windows")
    d <- unit_tempdir()
    pos_p <- file.path(d, "pos.i32")
    all_p <- file.path(d, "alleles.u8")
    rs_p <- file.path(d, "rs_by_row.i32")
    map_p <- file.path(d, "rs_map.i32")

    # 2 sequences: seq1 rows 1..3 (pos 10, 20, 30), seq2 rows 4..5 (pos 5, 15)
    pos <- c(10L, 20L, 30L, 5L, 15L)
    alleles <- as.raw(c(1L, 2L, 3L, 4L, 5L))
    writeBin(pos, pos_p, size = 4L)
    writeBin(alleles, all_p)

    tables <- list(c(100L, 200L, 300L), c(50, 2500000000))
    n_u32 <- .Call(MungeSumstats:::C_store_write_u32, rs_p, tables)
    expect_identical(n_u32, 5)
    expect_identical(
        .Call(MungeSumstats:::C_store_uint32_at, rs_p, 1:5, TRUE),
        c(100, 200, 300, 50, 2500000000)
    )
    expect_error(
        .Call(MungeSumstats:::C_store_uint32_at, rs_p, 5L, FALSE),
        "does not fit an integer"
    )

    # Map with small rsIDs
    small_tables <- list(c(10L, 20L, 30L), c(5L, 15L))
    n_map <- .Call(MungeSumstats:::C_store_build_map, map_p, small_tables, 31)
    expect_identical(n_map, 5)
    expect_identical(
        .Call(MungeSumstats:::C_store_rs_to_row, map_p,
              c(5, 10, 15, 20, 30, 99, -1, 10.5, NA_real_)),
        c(4L, 1L, 5L, 2L, 3L, NA_integer_, NA_integer_, NA_integer_, NA_integer_)
    )
    expect_identical(.Call(MungeSumstats:::C_store_int32_at, pos_p, c(4L, 2L)),
                     c(5L, 20L))
    expect_identical(.Call(MungeSumstats:::C_store_byte_at, all_p, c(1L, 5L)),
                     as.raw(c(1L, 5L)))

    # Sorted check & overlap search (including overlapping query intervals)
    expect_true(.Call(MungeSumstats:::C_store_pos_sorted, pos_p,
                      c(1, 4), c(3, 5)))
    ov <- .Call(MungeSumstats:::C_store_overlap_rows, pos_p,
                c(1, 4), c(3, 5), c(1L, 1L, 2L), c(10L, 15L, 10L),
                c(20L, 25L, 20L))
    expect_identical(ov, c(1L, 2L, 5L))

    # Duplicate rsID rejected
    expect_error(
        .Call(MungeSumstats:::C_store_build_map, map_p, list(c(1L, 1L)), 5),
        "two rows"
    )
    # Invalid path rejected cleanly
    expect_error(
        .Call(MungeSumstats:::C_store_rs_to_row, NA_character_, 1L),
        "single non-NA string"
    )
    expect_error(
        .Call(MungeSumstats:::C_store_int32_at, 123L, 1L),
        "single non-NA string"
    )
})

test_that("heap_headroom respects max_bytes cap and disable switch", {
    skip_on_os("windows")
    df <- data.frame(a = numeric(1000), b = numeric(1000))
    old <- options(MungeSumstats.heap_headroom_max_bytes = 1024)
    on.exit(options(old), add = TRUE)
    buf <- MungeSumstats:::heap_headroom(df)
    expect_true(is.raw(buf))
    expect_identical(length(buf), 1024L)

    options(MungeSumstats.heap_headroom_max_bytes = 0)
    expect_null(MungeSumstats:::heap_headroom(df))
})

test_that("check_dup_row does not corrupt key when a dup_col is missing", {
    dt <- data.table::data.table(SNP = c("rs1", "rs2"), CHR = "1", BP = 1:2)
    data.table::setkey(dt, SNP)
    expect_error(
        suppressMessages(MungeSumstats:::check_dup_row(
            dt, path = "", log_folder_ind = FALSE, check_save_out = NULL,
            tabix_index = FALSE, nThread = 1, log_files = list(),
            bi_allelic_filter = TRUE, check_dups = TRUE
        ))
    )
    expect_identical(data.table::key(dt), "SNP")
})

test_that("bind_kept_rows and map_distinct match baseline semantics", {
    dt <- data.table::data.table(SNP = c("rs1", "rs2", "rs3"), BP = 1:3)
    tail_dt <- data.table::data.table(SNP = "rs4", BP = 4L)
    expect_identical(
        MungeSumstats:::bind_kept_rows(dt, c(TRUE, FALSE, TRUE), tail_dt),
        data.table::rbindlist(list(dt[c(TRUE, FALSE, TRUE)], tail_dt))
    )
    chrs <- c("chr1", "chr23", "chrM", "chrMT", NA_character_, "chr1")
    f <- function(x) toupper(gsub("^M$", "MT", gsub("chr", "", x, ignore.case = TRUE)))
    expect_identical(MungeSumstats:::map_distinct(chrs, f), f(chrs))
})
