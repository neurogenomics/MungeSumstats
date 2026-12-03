# Unit tests for the dbSNP store (prebuild_tables' builder, the store's
# readers and their fall-backs) on a tiny SNPlocs table written under
# tempdir() by the test itself: 12 rows on sequences 1 and 2 of GRCh37, in
# five batches and two rowid tables. No file of the real store is read.

# A SNPlocs object over a tiny OnDiskLongTable in a fresh temp dir. It
# borrows the installed SNPlocs.Hsapiens.dbSNP155.GRCh37's descriptive
# slots and package name, so the store's directory and manifest name that
# package and version.
tiny_snplocs <- function(env = parent.frame()) {
    skip_without_ref37()
    real <- SNPlocs.Hsapiens.dbSNP155.GRCh37::SNPlocs.Hsapiens.dbSNP155.GRCh37
    si_real <- GenomeInfoDb::seqinfo(BSgenome::spatialIndex(real@snp_table))
    d <- file.path(unit_tempdir(env), "odlt")
    dir.create(d)
    df <- data.frame(pos = c(10177L, 10235L, 10352L, 10505L, 10506L, 10511L,
                             10539L, 10542L, 10133L, 10140L, 10143L, 10144L))
    df$alleles <- charToRaw("RYMKSWRYRYMK")
    si <- GenomicRanges::GRanges(
        rep(c("1", "2"), c(3L, 2L)),
        IRanges::IRanges(c(10177L, 10505L, 10539L, 10133L, 10144L),
                         c(10352L, 10511L, 10542L, 10143L, 10144L)),
        seqinfo = si_real[c("1", "2")])
    S4Vectors::mcols(si)$batchsize <- c(3L, 3L, 2L, 3L, 1L)
    BSgenome:::writeOnDiskLongTable(df, d, spatial_index = si)
    BSgenome:::writeOnDiskLongTableRowids(
        c(9L, 3L, 7L, 100L, 5L, 21L, 11L, 12L, 40L, 41L, 1L, 77L),
        nchunk = 2L, dirpath = d)
    BSgenome:::new_ODLT_SNPlocs(
        real@provider, real@provider_version, real@release_date,
        real@release_name, real@source_data_url, real@download_date,
        real@reference_genome, real@compatible_genomes, real@data_pkgname, d)
}

# Build the tiny object's store under a fresh store root (set as option
# MungeSumstats.store_dir for the calling test); returns list(x, dir, root).
tiny_store <- function(env = parent.frame()) {
    x <- tiny_snplocs(env)
    root <- file.path(unit_tempdir(env), "stores")
    withr::local_options(MungeSumstats.store_dir = root, .local_envir = env)
    version <- as.character(utils::packageVersion(x@data_pkgname))
    dir <- MungeSumstats:::dbsnp_store_path(root, x@data_pkgname, version)
    suppressMessages(MungeSumstats:::dbsnp_store_install(
        x, dir, x@data_pkgname, version))
    list(x = x, dir = dir, root = root, version = version)
}

tiny_genome <- function() {
    BSgenome.Hsapiens.1000genomes.hs37d5::BSgenome.Hsapiens.1000genomes.hs37d5
}

tiny_ids <- c("rs3", "rs100", "rs41", "rs999", "rs1")
tiny_ranges <- function() {
    GenomicRanges::GRanges(c("1", "2"),
                           IRanges::IRanges(c(10200L, 10140L),
                                            c(10510L, 10143L)))
}

# Overwrite one byte of a store file in place.
poke_byte <- function(path, offset, value) {
    con <- file(path, "r+b")
    on.exit(close(con))
    seek(con, offset, rw = "write")
    writeBin(as.raw(value), con)
}

test_that("a tiny store gives what BSgenome gives from the SNPlocs table", {
    s <- tiny_store()
    g <- tiny_genome()
    expect_true(file.exists(file.path(s$dir, "manifest.dcf")))
    store <- MungeSumstats:::dbsnp_store_for(s$x)
    expect_false(is.null(store))
    expect_identical(store$dir, s$dir)
    ref <- BSgenome::snpsById(s$x, tiny_ids, genome = g, ifnotfound = "drop")
    expect_identical(MungeSumstats:::snps_by_id(s$x, tiny_ids, g), ref)
    expect_identical(MungeSumstats:::rsids_from_store(s$x, tiny_ids, g),
                     MungeSumstats:::gpos_to_dt(ref))
    expect_identical(
        MungeSumstats:::snps_by_overlaps(s$x, tiny_ranges(), genome = g),
        BSgenome::snpsByOverlaps(s$x, tiny_ranges(), genome = g))
    # and with no store, the SNPlocs path gives the same
    withr::local_options(MungeSumstats.store_dir = unit_tempdir())
    expect_null(MungeSumstats:::dbsnp_store_for(s$x))
    expect_identical(MungeSumstats:::snps_by_id(s$x, tiny_ids, g), ref)
    # the readers by row, against the table itself
    rows <- c(12L, 1L, 5L)
    df <- BSgenome::getRowsFromOnDiskLongTable(s$x@snp_table, rows,
                                               with.rowids = TRUE)
    expect_identical(MungeSumstats:::dbsnp_store_pos(store, rows), df$pos)
    expect_identical(MungeSumstats:::dbsnp_store_alleles(store, rows),
                     df$alleles)
    expect_identical(MungeSumstats:::dbsnp_store_rowids(store, rows),
                     as.integer(df$rowids))
})

test_that("a store removed during a lookup falls back to the SNPlocs table", {
    s <- tiny_store()
    g <- tiny_genome()
    ref <- BSgenome::snpsById(s$x, tiny_ids, genome = g, ifnotfound = "drop")
    ov <- BSgenome::snpsByOverlaps(s$x, tiny_ranges(), genome = g)
    # the store as a lookup found it, then removed before it is read
    store <- MungeSumstats:::dbsnp_store_for(s$x)
    expect_true(file.rename(s$dir, paste0(s$dir, "-gone")))
    testthat::local_mocked_bindings(dbsnp_store_for = function(x) store)
    expect_message(r <- MungeSumstats:::rsids_from_store(s$x, tiny_ids, g),
                   "could not be read")
    expect_null(r)
    expect_message(r <- MungeSumstats:::snps_by_id(s$x, tiny_ids, g),
                   "could not be read")
    expect_identical(r, ref)
    expect_message(
        r <- MungeSumstats:::snps_by_overlaps(s$x, tiny_ranges(), genome = g),
        "could not be read")
    expect_identical(r, ov)
})

test_that("a damaged store stops with an error naming it and the rebuild", {
    s <- tiny_store()
    g <- tiny_genome()
    store <- MungeSumstats:::dbsnp_store_for(s$x)
    paths <- store$paths
    # an allele code that is not an IUPAC code, at a row no spot check reads
    poke_byte(paths$alleles, 1L, 0x00)
    expect_false(is.null(MungeSumstats:::dbsnp_store_for(s$x)))
    err <- expect_error(MungeSumstats:::snps_by_id(s$x, "rs3", g),
                        class = "mss_store_damaged")
    expect_match(conditionMessage(err), s$dir, fixed = TRUE)
    expect_match(conditionMessage(err),
                 'prebuild_tables("155", "GRCh37", overwrite = TRUE)',
                 fixed = TRUE)
    expect_error(MungeSumstats:::rsids_from_store(s$x, "rs3", g),
                 class = "mss_store_damaged")
    expect_error(
        MungeSumstats:::snps_by_overlaps(s$x, tiny_ranges(), genome = g),
        class = "mss_store_damaged")
    # the same damage at a row the check at open reads: found on opening
    poke_byte(paths$alleles, 0L, 0x00)
    expect_error(MungeSumstats:::dbsnp_store_for(s$x),
                 class = "mss_store_damaged")
    # prebuild over a damaged store rebuilds it (no overwrite needed)
    expect_message(
        MungeSumstats:::dbsnp_store_install(s$x, s$dir, s$x@data_pkgname,
                                            s$version),
        "is damaged")
    expect_false(is.null(MungeSumstats:::dbsnp_store_for(s$x)))
    # an rsID index entry that points past the last row (rs3 -> row 13)
    con <- file(paths$rs_map, "r+b")
    seek(con, 3L * 4L, rw = "write")
    writeBin(13L, con, size = 4L)
    close(con)
    expect_error(MungeSumstats:::snps_by_id(s$x, "rs3", g),
                 "rs_map.i32 points past the last row",
                 class = "mss_store_damaged")
})

test_that("prebuild replaces a store whole and removes killed builds", {
    s <- tiny_store()
    parent <- dirname(s$dir)
    base <- basename(s$dir)
    owner <- function(d, host, pid) {
        dir.create(d)
        write.dcf(data.frame(host = host, pid = pid),
                  file.path(d, MungeSumstats:::store_owner_file))
    }
    host <- Sys.info()[["nodename"]]
    # a dead process of this host: a pid above any the system hands out
    dead <- file.path(parent, paste0(base, ".build-dead"))
    owner(dead, host, 2147483646L)
    alive <- file.path(parent, paste0(base, ".build-alive"))
    owner(alive, host, Sys.getpid())
    other_host <- file.path(parent, paste0(base, ".build-otherhost"))
    owner(other_host, paste0(host, "-not"), 2147483646L)
    fresh <- file.path(parent, paste0(base, ".build-noowner"))
    dir.create(fresh)
    old <- file.path(parent, paste0(base, ".old-cut"))
    dir.create(old)
    expect_setequal(MungeSumstats:::stale_store_dirs(s$dir), c(dead, old))
    expect_message(
        MungeSumstats:::dbsnp_store_install(s$x, s$dir, s$x@data_pkgname,
                                            s$version, overwrite = TRUE),
        "left by an earlier build")
    left <- list.files(parent)
    expect_setequal(left, c(base, basename(c(alive, other_host, fresh))))
    expect_false(file.exists(file.path(s$dir,
                                       MungeSumstats:::store_owner_file)))
    expect_false(is.null(MungeSumstats:::dbsnp_store_for(s$x)))
    # an existing store is kept without overwrite
    expect_message(
        MungeSumstats:::dbsnp_store_install(s$x, s$dir, s$x@data_pkgname,
                                            s$version),
        "exists")
})

test_that("prebuild_tables and the store root validate their arguments", {
    skip_on_os("windows")
    expect_error(MungeSumstats::prebuild_tables(144.9), "whole number")
    expect_error(MungeSumstats::prebuild_tables("15x"), "whole number")
    expect_error(MungeSumstats::prebuild_tables(c(144, 155)), "whole number")
    expect_error(MungeSumstats::prebuild_tables(155, threads = 2.7),
                 "`threads`")
    expect_error(MungeSumstats::prebuild_tables(155, threads = 0), "`threads`")
    expect_error(MungeSumstats::prebuild_tables(155, overwrite = NA),
                 "`overwrite`")
    expect_error(MungeSumstats::prebuild_tables(155, ref_genome = NA),
                 "ref_genome")
    expect_error(MungeSumstats::prebuild_tables(155, store_dir = NA),
                 "`store_dir` must be one directory path")
    expect_error(MungeSumstats::prebuild_tables(155, store_dir = c("a", "b")),
                 "`store_dir` must be one directory path")
    # the root: a relative store_dir is taken from the working directory;
    # a relative or malformed option or variable is refused
    wd <- unit_tempdir()
    withr::local_dir(wd)
    expect_identical(MungeSumstats:::dbsnp_store_root("rel"),
                     file.path(getwd(), "rel"))
    withr::local_options(MungeSumstats.store_dir = "rel")
    expect_error(MungeSumstats:::dbsnp_store_root(), "must be an absolute path",
                 class = "mss_store_dir_invalid")
    withr::local_options(MungeSumstats.store_dir = NA_character_)
    expect_error(MungeSumstats:::dbsnp_store_root(),
                 class = "mss_store_dir_invalid")
    withr::local_options(MungeSumstats.store_dir = NULL)
    withr::local_envvar(MUNGESUMSTATS_STORE_DIR = "rel")
    expect_error(MungeSumstats:::dbsnp_store_root(),
                 "MUNGESUMSTATS_STORE_DIR", class = "mss_store_dir_invalid")
    withr::local_envvar(MUNGESUMSTATS_STORE_DIR = file.path(wd, "abs"))
    expect_identical(MungeSumstats:::dbsnp_store_root(), file.path(wd, "abs"))
})

test_that("format_sumstats' store lookup ignores a malformed store option", {
    x <- tiny_snplocs()
    withr::local_options(MungeSumstats.store_dir = c("a", "b"))
    expect_message(r <- MungeSumstats:::dbsnp_store_for(x),
                   "No dbSNP store is used")
    expect_null(r)
})

test_that("a store directory that cannot be written stops prebuild clearly", {
    skip_on_os("windows")
    x <- tiny_snplocs()
    ro <- file.path(unit_tempdir(), "ro")
    dir.create(ro)
    Sys.chmod(ro, "0555")
    on.exit(Sys.chmod(ro, "0755"), add = TRUE)
    skip_if(file.access(ro, 2L) == 0L, "running as a user who can write")
    version <- as.character(utils::packageVersion(x@data_pkgname))
    dir <- MungeSumstats:::dbsnp_store_path(ro, x@data_pkgname, version)
    expect_error(
        suppressMessages(MungeSumstats:::dbsnp_store_install(
            x, dir, x@data_pkgname, version)),
        "cannot write to")
})

test_that("the store's C readers check the path's length", {
    skip_on_os("windows")
    for (f in c("C_store_rs_to_row", "C_store_int32_at", "C_store_byte_at")) {
        sym <- get(f, envir = asNamespace("MungeSumstats"))
        expect_error(.Call(sym, character(0), 1L), "single non-NA string")
        expect_error(.Call(sym, c("a", "b"), 1L), "single non-NA string")
    }
    expect_error(.Call(MungeSumstats:::C_store_write_u32, character(0),
                       list(1L)), "single non-NA string")
    expect_error(.Call(MungeSumstats:::C_store_build_map, character(0),
                       list(1L), 2), "single non-NA string")
    expect_null(.Call(MungeSumstats:::C_twobit_bases, character(0), "1", 1L,
                      1L))
})

test_that("heap_headroom is not capped unless the option is set", {
    skip_on_os("windows")
    withr::local_options(MungeSumstats.heap_headroom_max_bytes = NULL)
    df <- data.frame(a = numeric(1000), b = numeric(1000))
    buf <- MungeSumstats:::heap_headroom(df)
    expect_identical(length(buf), as.integer(96 * 1000 * 2 * 8))
    expect_identical(MungeSumstats:::heap_headroom_max_bytes_default, Inf)
})

test_that("SNP ids read as numbers are matched as text, as a join did", {
    expect_identical(MungeSumstats:::snp_in(c(11L, 22L, 33L), c("11", "22")),
                     c(TRUE, TRUE, FALSE))
    expect_identical(MungeSumstats:::snp_in(c("rs1", NA), c("rs1", NA)),
                     c(TRUE, TRUE))
    # check_on_ref_genome with an integer SNP column and a reference table
    # whose SNP is character: rows matched as text, none dropped in error
    dt <- data.table::data.table(SNP = c(11L, 22L, 33L), A1 = "A", A2 = "G",
                                 P = c(0.1, 0.2, 0.3))
    rsids <- data.table::data.table(SNP = c("11", "22"), ref_allele = "A")
    data.table::setkey(rsids, SNP)
    out <- suppressMessages(MungeSumstats:::check_on_ref_genome(
        sumstats_dt = dt, path = "", ref_genome = "GRCh37",
        on_ref_genome = TRUE, indels = FALSE, rsids = rsids,
        imputation_ind = FALSE, log_folder_ind = FALSE,
        check_save_out = list(), tabix_index = FALSE, nThread = 1L,
        log_files = list(), dbSNP = 155, dbSNP_tarball = NULL))
    expect_identical(sort(out$sumstats_dt$SNP), c(11L, 22L))
})

test_that("ids that are not valid in their encoding warn as grep() did", {
    bad <- c("rs1", "rs2\xa0", "rs3", "4:5\xa0")
    Encoding(bad) <- "unknown"
    skip_if(validUTF8(bad[2]) || !l10n_info()[["UTF-8"]],
            "needs a UTF-8 session")
    warnings_of <- function(expr) {
        w <- character()
        v <- withCallingHandlers(expr, warning = function(c) {
            w <<- c(w, conditionMessage(c))
            invokeRestart("muffleWarning")
        })
        list(value = v, warnings = w)
    }
    expect_false(MungeSumstats:::snp_ids_ascii(bad))
    expect_true(MungeSumstats:::snp_ids_ascii(c("rs1", NA)))
    expect_identical(warnings_of(MungeSumstats:::snp_starts_rs(bad)),
                     warnings_of(grepl("^rs", bad)))
    rows <- MungeSumstats:::not_plain_rs_rows(bad)
    expect_identical(
        warnings_of(MungeSumstats:::grepl_not_plain_rs(":", bad, rows,
                                                       fixed = TRUE)),
        warnings_of(grepl(":", bad)))
    # check_multi_rs_snp: the warnings of its two original passes
    dt <- data.table::data.table(SNP = bad, P = 0.1)
    got <- warnings_of(suppressMessages(MungeSumstats:::check_multi_rs_snp(
        data.table::copy(dt), path = "", remove_multi_rs_snp = FALSE,
        imputation_ind = FALSE, log_folder_ind = FALSE,
        check_save_out = list(), tabix_index = FALSE, nThread = 1L,
        log_files = list())))
    want <- warnings_of({
        grepl("[[:punct:]]rs", bad)
        grepl("[[:punct:]] rs", bad)
    })
    expect_identical(got$warnings, want$warnings)
    expect_identical(got$value$sumstats_dt, dt)
})

test_that("check_no_snp's Rd usage lists every argument of the function", {
    rd <- testthat::test_path("..", "..", "man", "check_no_snp.Rd")
    skip_if_not(file.exists(rd), "no man/ directory (installed package)")
    lines <- readLines(rd)
    from <- grep("^\\\\usage\\{", lines) + 1L
    to <- from + which(lines[from:length(lines)] == "}")[1L] - 2L
    args <- as.list(str2lang(paste(lines[from:to], collapse = "")))[-1L]
    # an argument without a default is a bare name, one with a default is
    # named
    arg_names <- ifelse(nzchar(names(args)), names(args),
                        vapply(args, deparse, character(1)))
    expect_identical(unname(arg_names),
                     names(formals(MungeSumstats:::check_no_snp)))
})
