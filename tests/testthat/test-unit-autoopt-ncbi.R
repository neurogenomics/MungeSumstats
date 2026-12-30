# Unit tests for prebuild_tables' second source, NCBI's dbSNP VCF: the URL
# builder (a pure function), the download (its network calls mocked), and
# the store built from a tiny hand-made VCF in testdata-unit/ncbi, gzipped
# by the test (dbSNP
# "999", GRCh37: SNVs on 1, 2, X, Y and MT, a multi-allelic site, two
# indels, an ALT N and a REF N, an rs above 2^31, an rs on X and on Y (as in the pseudoautosomal
# regions; kept on Y), a line without an rs ID, an unknown contig, X out of
# order). No test touches the network.

# The tiny VCF gzipped (as NCBI's are) in a fresh temp dir; the repository
# keeps it as text.
tiny_vcf <- function(env = parent.frame()) {
    p <- file.path(unit_tempdir(env), "tiny-dbsnp999-GRCh37.vcf.gz")
    con <- gzfile(p, "w")
    writeLines(readLines(testthat::test_path("testdata-unit", "ncbi",
                                             "tiny-dbsnp999-GRCh37.vcf")),
               con)
    close(con)
    p
}

# The rows the store must hold, in its row order.
tiny_rows <- data.frame(
    seq = c(rep("1", 9L), rep("2", 6L), "X", "X", "Y", "Y", "MT", "MT"),
    pos = c(10177L, 10235L, 10352L, 10505L, 10506L, 10511L, 10511L, 10539L,
            10542L, 10133L, 10140L, 10143L, 10144L, 10160L, 10170L, 2699999L,
            2700000L, 10100L, 2655180L, 73L, 150L),
    rs = c(9, 3, 7, 100, 5, 21, 22, 11, 12, 40, 3000000000, 41, 1, 78, 79,
           201, 200, 300, 202, 3087742, 62581312),
    alleles = c("R", "Y", "M", "K", "S", "W", "N", "H", "Y", "R", "Y", "M",
                "V", "W", "N", "Y", "R", "Y", "G", "R", "Y"),
    stringsAsFactors = FALSE)

archive_listing <- c(
    '<a href="/snp/archive/b155/">Parent Directory</a>',
    '<a href="GCF_000001405.25.gz">GCF_000001405.25.gz</a>',
    '<a href="GCF_000001405.39.gz">GCF_000001405.39.gz</a>')
latest_listing <- c(
    '<a href="CHECKSUMS">CHECKSUMS</a>',
    '<a href="GCF_000001405.25.gz">GCF_000001405.25.gz</a>',
    '<a href="GCF_000001405.25.gz.md5">GCF_000001405.25.gz.md5</a>',
    '<a href="GCF_000001405.25.gz.tbi">GCF_000001405.25.gz.tbi</a>',
    '<a href="GCF_000001405.25.gz.tbi.md5">x</a>',
    '<a href="GCF_000001405.40.gz">GCF_000001405.40.gz</a>',
    '<a href="GCF_000001405.40.gz.md5">GCF_000001405.40.gz.md5</a>',
    '<a href="GCF_000001405.40.gz.tbi">GCF_000001405.40.gz.tbi</a>')

# The route-2 store of the tiny VCF under a fresh root (set as option
# MungeSumstats.store_dir for the calling test).
tiny_ncbi_store <- function(env = parent.frame()) {
    skip_on_os("windows")
    root <- file.path(unit_tempdir(env), "stores")
    withr::local_options(MungeSumstats.store_dir = root, .local_envir = env)
    dir <- suppressMessages(MungeSumstats::prebuild_tables(
        999, "GRCh37", vcf = tiny_vcf(env)))
    list(dir = dir, root = root)
}

# A SNPlocs object over an OnDiskLongTable of 'rows' (one batch per
# sequence), with the installed SNPlocs.Hsapiens.dbSNP155.GRCh37's slots,
# and its store built by route 1 under 'root'.
tiny_route1 <- function(rows, root, env = parent.frame()) {
    skip_without_ref37()
    real <- SNPlocs.Hsapiens.dbSNP155.GRCh37::SNPlocs.Hsapiens.dbSNP155.GRCh37
    si_real <- GenomeInfoDb::seqinfo(BSgenome::spatialIndex(real@snp_table))
    d <- file.path(unit_tempdir(env), "odlt")
    dir.create(d)
    df <- data.frame(pos = rows$pos)
    df$alleles <- charToRaw(paste(rows$alleles, collapse = ""))
    runs <- rle(rows$seq)
    last <- cumsum(runs$lengths)
    first <- c(1L, last[-length(last)] + 1L)
    si <- GenomicRanges::GRanges(
        runs$values, IRanges::IRanges(rows$pos[first], rows$pos[last]),
        seqinfo = si_real)
    S4Vectors::mcols(si)$batchsize <- runs$lengths
    BSgenome:::writeOnDiskLongTable(df, d, spatial_index = si)
    BSgenome:::writeOnDiskLongTableRowids(rows$rs, nchunk = 2L, dirpath = d)
    x <- BSgenome:::new_ODLT_SNPlocs(
        real@provider, real@provider_version, real@release_date,
        real@release_name, real@source_data_url, real@download_date,
        real@reference_genome, real@compatible_genomes, real@data_pkgname, d)
    version <- as.character(utils::packageVersion(x@data_pkgname))
    dir <- MungeSumstats:::dbsnp_store_path(root, x@data_pkgname, version)
    suppressMessages(MungeSumstats:::dbsnp_store_install(
        x, dir, x@data_pkgname, version))
    x
}

test_that("the NCBI URL is derived from the release and the build", {
    f <- MungeSumstats:::ncbi_vcf_url
    expect_identical(
        f(155, "GRCh37", archive_listing),
        "https://ftp.ncbi.nih.gov/snp/archive/b155/VCF/GCF_000001405.25.gz")
    expect_identical(
        f(155, "GRCh38", archive_listing),
        "https://ftp.ncbi.nih.gov/snp/archive/b155/VCF/GCF_000001405.39.gz")
    expect_identical(
        f(157, "GRCh38", latest_listing, latest = TRUE),
        "https://ftp.ncbi.nih.gov/snp/latest_release/VCF/GCF_000001405.40.gz")
    expect_null(f(155, "GRCh38", archive_listing[1:2]))
    g <- MungeSumstats:::ncbi_vcf_file
    expect_false(g("GRCH37", archive_listing)$md5)
    expect_true(g("GRCH37", latest_listing)$md5)
    expect_identical(g("GRCH38", latest_listing)$assembly, "GRCh38.p14")
    expect_identical(g("GRCH38", archive_listing)$assembly, "GRCh38.p13")
    expect_identical(g("GRCH37", archive_listing)$assembly, "GRCh37.p13")
    expect_identical(MungeSumstats:::ncbi_release_of_notes(
        c("dbSNP build 157 release notes", "", "Total RS: 1")), 157L)
    expect_identical(MungeSumstats:::ncbi_release_of_notes("nothing"),
                     NA_integer_)
})

test_that("a release only in latest_release is found there, others stop", {
    base <- "https://ftp.ncbi.nih.gov/snp/"
    testthat::local_mocked_bindings(ncbi_http_text = function(url) {
        if (url == paste0(base, "latest_release/release_notes.txt"))
            return(c("dbSNP build 158 release notes", ""))
        if (url == paste0(base, "latest_release/VCF/")) return(latest_listing)
        if (url == paste0(base, "archive/b155/VCF/")) return(archive_listing)
        NULL
    })
    loc <- MungeSumstats:::ncbi_locate(158L, "GRCH38")
    expect_identical(loc$url, paste0(base, "latest_release/VCF/",
                                     "GCF_000001405.40.gz"))
    expect_identical(loc$md5_url, paste0(loc$url, ".md5"))
    loc <- MungeSumstats:::ncbi_locate(155L, "GRCH37")
    expect_identical(loc$url, paste0(base, "archive/b155/VCF/",
                                     "GCF_000001405.25.gz"))
    expect_null(loc$md5_url)
    expect_error(MungeSumstats:::ncbi_locate(999L, "GRCH37"),
                 "NCBI has no dbSNP 999 VCF .*latest_release \\(dbSNP 158\\)")
})

test_that("a download resumes, and is checked by md5 or by size", {
    src <- file.path(unit_tempdir(), "remote.gz")
    writeBin(as.raw(rep_len(0:255, 5000L)), src)
    md5 <- unname(tools::md5sum(src))
    calls <- list()
    testthat::local_mocked_bindings(
        ncbi_http_head = function(url)
            list(status = 200L, length = 5000, ranges = TRUE),
        ncbi_http_get = function(url, dest, from = 0) {
            calls[[length(calls) + 1L]] <<- from
            con <- file(src, "rb")
            on.exit(close(con))
            seek(con, from)
            b <- readBin(con, "raw", 5000L)
            out <- file(dest, if (from > 0) "ab" else "wb")
            writeBin(b, out)
            close(out)
        },
        ncbi_http_text = function(url) paste0(md5, "  remote.gz"))
    d <- unit_tempdir()
    dest <- file.path(d, "GCF_000001405.25.gz")
    # a partial download of 1200 bytes is resumed from byte 1200
    file.copy(src, paste0(dest, ".part"))
    con <- file(paste0(dest, ".part"), "r+b")
    truncated <- readBin(con, "raw", 1200L)
    close(con)
    writeBin(truncated, paste0(dest, ".part"))
    got <- suppressMessages(MungeSumstats:::ncbi_download(
        "https://x/GCF_000001405.25.gz", dest, md5_url = "https://x/md5"))
    expect_identical(attr(got, "checked"), "md5")
    expect_identical(calls, list(1200))
    expect_identical(unname(tools::md5sum(dest)), md5)
    expect_false(file.exists(paste0(dest, ".part")))
    # a complete file is not fetched again
    suppressMessages(MungeSumstats:::ncbi_download(
        "https://x/GCF_000001405.25.gz", dest, md5_url = "https://x/md5"))
    expect_length(calls, 1L)
    # no md5 published: checked by size, and said so
    expect_message(got <- MungeSumstats:::ncbi_download(
        "https://x/GCF_000001405.25.gz", dest), "publishes no checksum")
    expect_identical(attr(got, "checked"), "size")
    # a wrong md5: the file is set aside and the call stops
    testthat::local_mocked_bindings(
        ncbi_http_text = function(url) strrep("0", 32))
    expect_error(suppressMessages(MungeSumstats:::ncbi_download(
        "https://x/GCF_000001405.25.gz", dest, md5_url = "https://x/md5")),
        "md5 sum of the download")
    expect_false(file.exists(dest))
    expect_true(file.exists(paste0(dest, ".bad-md5")))
    # a download cut short stops and can be resumed
    testthat::local_mocked_bindings(
        ncbi_http_get = function(url, dest, from = 0)
            writeBin(as.raw(1:10), dest))
    expect_error(suppressMessages(MungeSumstats:::ncbi_download(
        "https://x/GCF_000001405.25.gz", dest)), "stopped at 10 of 5000")
})

test_that("the store from a tiny VCF holds the SNVs, as SNPlocs would", {
    s <- tiny_ncbi_store()
    m <- as.list(read.dcf(file.path(s$dir, "manifest.dcf"))[1L, ])
    expect_identical(m$version, "ncbi")
    expect_identical(m$package, "SNPlocs.Hsapiens.dbSNP999.GRCh37")
    expect_identical(m$rowids_type, "double")
    expect_identical(m$dropped_repeated_rs, "1")
    expect_identical(m$seq_names, "1,2,X,Y,MT")
    x <- MungeSumstats::load_snp_loc_data("GRCh37", 999)
    expect_s4_class(x, "ODLT_SNPlocs")
    df <- BSgenome::getRowsFromOnDiskLongTable(
        x@snp_table, seq_len(nrow(tiny_rows)), with.rowids = TRUE)
    expect_identical(nrow(x@snp_table), nrow(tiny_rows))
    expect_identical(as.character(df$seqnames), tiny_rows$seq)
    expect_identical(df$pos, tiny_rows$pos)
    expect_identical(rawToChar(df$alleles, multiple = TRUE), tiny_rows$alleles)
    expect_identical(df$rowids, tiny_rows$rs)
    # the store's files hold the same rows, and the reader maps them
    store <- MungeSumstats:::dbsnp_store_for(x)
    expect_identical(store$dir, s$dir)
    rows <- seq_len(nrow(tiny_rows))
    expect_identical(MungeSumstats:::dbsnp_store_pos(store, rows),
                     tiny_rows$pos)
    expect_identical(MungeSumstats:::dbsnp_store_rowids(store, rows),
                     tiny_rows$rs)
    expect_identical(MungeSumstats:::dbsnp_store_rows(
        store, c(9, 3000000000, 404, 300, 62581312)),
        c(1L, 11L, NA, 18L, 21L))
    # a second call finds the store and builds nothing
    expect_message(MungeSumstats::prebuild_tables(999, "GRCh37",
                                                  vcf = tiny_vcf()),
                   "exists")
})

test_that("a store from NCBI answers lookups as a SNPlocs store does", {
    s <- tiny_ncbi_store()
    x1 <- tiny_route1(tiny_rows, s$root)
    x2 <- MungeSumstats::load_snp_loc_data("GRCh37", 999)
    expect_false(is.null(MungeSumstats:::dbsnp_store_for(x1)))
    expect_false(is.null(MungeSumstats:::dbsnp_store_for(x2)))
    g <- BSgenome.Hsapiens.1000genomes.hs37d5::BSgenome.Hsapiens.1000genomes.hs37d5
    ids <- c("rs9", "rs3000000000", "rs22", "rs202", "rs3087742", "rs201",
             "rs404", "rs1", "rs300")
    ranges <- GenomicRanges::GRanges(
        c("1", "2", "X", "MT", "X", "Y"),
        IRanges::IRanges(c(10500L, 10130L, 2699990L, 1L, 60000L, 10000L),
                         c(10540L, 10145L, 2700010L, 200L, 60200L, 10200L)))
    r1 <- MungeSumstats:::snps_by_id(x1, ids, g)
    expect_identical(MungeSumstats:::snps_by_id(x2, ids, g), r1)
    expect_identical(MungeSumstats:::rsids_from_store(x2, ids, g),
                     MungeSumstats:::rsids_from_store(x1, ids, g))
    o1 <- MungeSumstats:::snps_by_overlaps(x1, ranges, genome = g)
    expect_identical(MungeSumstats:::snps_by_overlaps(x2, ranges, genome = g),
                     o1)
    # and BSgenome on the store's own table gives the same
    expect_identical(BSgenome::snpsById(x2, ids, genome = g,
                                        ifnotfound = "drop"), r1)
    expect_identical(BSgenome::snpsByOverlaps(x2, ranges, genome = g), o1)
})

test_that("format_sumstats gives the same with an NCBI store as with SNPlocs", {
    s <- tiny_ncbi_store()
    x1 <- tiny_route1(tiny_rows, s$root)
    # reference bases of hs37d5 at these rows: 1:10177 A, 1:10235 T,
    # 1:10511 G, 2:10140 C, 2:10143 A, X:2700000 A, MT:73 A, MT:150 C
    ss <- unit_sumstats(
        SNP = c("rs9", "rs3", "rs22", "rs3000000000", "rs41", "rs404",
                "rs200", "rs3087742", "rs62581312"),
        CHR = c("1", "1", "1", "2", "2", "2", "X", "MT", "MT"),
        BP = c(10177L, 10235L, 10511L, 10140L, 10143L, 10150L, 2700000L, 73L,
               150L),
        A1 = c("A", "T", "G", "C", "C", "G", "A", "A", "C"),
        A2 = c("G", "C", "A", "T", "A", "A", "G", "G", "T"),
        BETA = seq(0.1, 0.9, by = 0.1), SE = 0.01, P = 0.01)
    run <- function() unit_format(data.table::copy(ss), dbSNP = 999,
                                  on_ref_genome = TRUE,
                                  allele_flip_check = TRUE,
                                  bi_allelic_filter = TRUE,
                                  rmv_chr = NULL)
    got2 <- run()
    testthat::local_mocked_bindings(load_snp_loc_data = function(...) x1)
    got1 <- run()
    expect_identical(got2, got1)
    expect_identical(sort(got2$SNP), sort(c("rs9", "rs3", "rs3000000000",
                                            "rs41", "rs200", "rs3087742",
                                            "rs62581312")))
})

test_that("route 2's checks: header, rs range, arguments", {
    skip_on_os("windows")
    root <- file.path(unit_tempdir(), "stores")
    withr::local_options(MungeSumstats.store_dir = root)
    # the header names another release, or another build
    expect_error(MungeSumstats::prebuild_tables(998, "GRCh37",
                                                vcf = tiny_vcf()),
                 "is dbSNP 999")
    expect_error(MungeSumstats::prebuild_tables(999, "GRCh38",
                                                vcf = tiny_vcf()),
                 "is on GRCh37.p13")
    # an rs number above 2^32 - 1 stops, as a SNPlocs package's would
    v <- file.path(unit_tempdir(), "big.vcf")
    writeLines(c("##fileformat=VCFv4.2", "##dbSNP_BUILD_ID=999",
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
                 "NC_000001.10\t100\trs1\tA\tG\t.\t.\t.",
                 "NC_000001.10\t200\trs4294967296\tA\tG\t.\t.\t."), v)
    expect_error(suppressMessages(MungeSumstats::prebuild_tables(
        999, "GRCh37", vcf = v)), "rs4294967296 is above 4294967295")
    expect_length(list.files(file.path(root, "dbsnp")), 0L)
    # no line kept: the wrong build's contigs
    writeLines(c("##fileformat=VCFv4.2",
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
                 "NC_000001.11\t100\trs1\tA\tG\t.\t.\t."), v)
    expect_error(suppressMessages(MungeSumstats::prebuild_tables(
        999, "GRCh37", vcf = v)), "no single-nucleotide variant")
    # a gzip file cut short
    cut <- file.path(unit_tempdir(), "cut.vcf.gz")
    b <- readBin(tiny_vcf(), "raw", 1e5)
    writeBin(b[seq_len(length(b) - 4L)], cut)
    expect_error(suppressMessages(MungeSumstats::prebuild_tables(
        999, "GRCh37", vcf = cut)), "cut short|damaged")
    # arguments
    expect_error(MungeSumstats::prebuild_tables(999, vcf = tiny_vcf(),
                                                source = "snplocs"),
                 "cannot be used with source")
    expect_error(MungeSumstats::prebuild_tables(999, source = "snplocs"),
                 "or use source = \"ncbi\"")
    expect_error(MungeSumstats::prebuild_tables(999, vcf = c("a", "b")),
                 "`vcf` must be one file path")
    expect_error(MungeSumstats::prebuild_tables(999, vcf = "/no/such/file"),
                 "`vcf` must be the path of an existing file")
    expect_error(MungeSumstats::prebuild_tables(999, source = "web"),
                 "should be one of")
    # format_sumstats builds nothing: with no store, dbSNP 999 is refused
    expect_error(suppressMessages(MungeSumstats::load_snp_loc_data("GRCh37", 999)),
                 "Please install")
})
