# Unit tests for writing output and the helpers around it: write_sumstats,
# index_tabular, convert_sumstats, check_ldsc_format, preview_sumstats,
# report_summary and formatted_example. None needs a reference package.

io_expected_tsv <- c(
    "SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP",
    "rs1\t1\t100\tA\tG\t0.1\t0.01\t0.01",
    "rs2\t1\t200\tC\tT\t-0.2\t0.02\t0.02",
    "rs3\t2\t300\tG\tA\t0.3\t0.03\t0.03"
)

io_is_gzip <- function(path) {
    identical(readBin(path, "raw", 2L), as.raw(c(0x1f, 0x8b)))
}

test_that("write_sumstats writes the exact tab-separated text", {
    d <- unit_tempdir()
    p <- file.path(d, "out.tsv")
    expect_message(
        MungeSumstats::write_sumstats(unit_sumstats(), save_path = p),
        "Writing in tabular format")
    expect_identical(readLines(p), io_expected_tsv)
    expect_false(io_is_gzip(p))
})

test_that("write_sumstats gzips a .tsv.gz path and returns it on request", {
    d <- unit_tempdir()
    p <- file.path(d, "out.tsv.gz")
    out <- suppressMessages(MungeSumstats::write_sumstats(
        unit_sumstats(), save_path = p, return_path = TRUE))
    expect_identical(out, p)
    expect_true(io_is_gzip(p))
    expect_identical(readLines(p), io_expected_tsv)
    # Without return_path nothing is returned.
    expect_null(suppressMessages(MungeSumstats::write_sumstats(
        unit_sumstats(), save_path = p)))
})

test_that("write_sumstats writes commas, quotes and empty NA fields for csv", {
    d <- unit_tempdir()
    p <- file.path(d, "out.csv")
    dt <- unit_sumstats(BETA = c(0.1, NA, 0.3),
                        SNP = c("rs1", "rs2", "rs3"),
                        NOTE = c("a,b", "c", NA))
    suppressMessages(MungeSumstats::write_sumstats(dt, save_path = p,
                                                   sep = ","))
    expect_identical(readLines(p), c(
        "SNP,CHR,BP,A1,A2,BETA,SE,P,NOTE",
        "rs1,1,100,A,G,0.1,0.01,0.01,\"a,b\"",
        "rs2,1,200,C,T,,0.02,0.02,c",
        "rs3,2,300,G,A,0.3,0.03,0.03,"
    ))
})

test_that("write_sumstats writes NA as the text NA for tab-separated files", {
    d <- unit_tempdir()
    p <- file.path(d, "out.tsv")
    dt <- unit_sumstats(BETA = c(0.1, NA, 0.3))
    suppressMessages(MungeSumstats::write_sumstats(dt, save_path = p))
    expect_identical(readLines(p)[3], "rs2\t1\t200\tC\tT\tNA\t0.02\t0.02")
})

test_that("write_sumstats checks the save path on request", {
    d <- unit_tempdir()
    out <- suppressMessages(MungeSumstats::write_sumstats(
        unit_sumstats(), save_path = file.path(d, "out.vcf"),
        save_path_check = TRUE, return_path = TRUE))
    expect_identical(out, file.path(d, "out.tsv.gz"))
    expect_identical(readLines(out), io_expected_tsv)
})

test_that("write_sumstats sorts and tabix-indexes a tabular file", {
    skip_if_not_installed("Rsamtools")
    d <- unit_tempdir()
    dt <- unit_sumstats()[c(3, 2, 1)]
    out <- suppressMessages(MungeSumstats::write_sumstats(
        dt, save_path = file.path(d, "out.tsv.gz"), tabix_index = TRUE,
        return_path = TRUE))
    expect_identical(out, file.path(d, "out.tsv.bgz"))
    expect_true(file.exists(paste0(out, ".tbi")))
    # The uncompressed temporary file is removed.
    expect_identical(sort(list.files(d)), c("out.tsv.bgz", "out.tsv.bgz.tbi"))
    expect_identical(readLines(out), io_expected_tsv)
    hit <- Rsamtools::scanTabix(out, param = GenomicRanges::GRanges(
        "1:150-250"))[[1]]
    expect_identical(hit, io_expected_tsv[3])
})

test_that("write_sumstats writes a bgzipped VCF with A1 as REF and A2 as ALT", {
    d <- unit_tempdir()
    out <- suppressMessages(MungeSumstats::write_sumstats(
        unit_sumstats(), save_path = file.path(d, "out.vcf.bgz"),
        write_vcf = TRUE, return_path = TRUE))
    expect_identical(out, file.path(d, "out.vcf.bgz"))
    expect_true(io_is_gzip(out))
    lines <- readLines(out)
    expect_match(lines[1], "^##fileformat=VCFv4")
    body <- data.table::fread(text = lines[startsWith(lines, "#CHROM") |
                                               !startsWith(lines, "#")])
    expect_identical(body[["#CHROM"]], c(1L, 1L, 2L))
    expect_identical(body$POS, c(100L, 200L, 300L))
    expect_identical(body$REF, c("A", "C", "G"))
    expect_identical(body$ALT, c("G", "T", "A"))
})

test_that("write_sumstats refuses an IEU OpenGWAS VCF without SNP or ref_genome", {
    d <- unit_tempdir()
    expect_error(
        suppressMessages(MungeSumstats::write_sumstats(
            unit_sumstats(), save_path = file.path(d, "out.vcf.bgz"),
            write_vcf = TRUE, save_format = "openGWAS")),
        "ref_genome must be provided when write_vcf=TRUE")
    expect_error(
        suppressMessages(MungeSumstats::write_sumstats(
            unit_sumstats(SNP = NULL), save_path = file.path(d, "o.vcf.bgz"),
            write_vcf = TRUE, save_format = "openGWAS",
            ref_genome = "GRCh37")),
        "SNP/RSID is required for IEU OpenGWAS format VCFs")
})

test_that("index_tabular bgzips and indexes a plain file", {
    skip_if_not_installed("Rsamtools")
    d <- unit_tempdir()
    p <- file.path(d, "in.tsv")
    writeLines(io_expected_tsv, p)
    out <- suppressMessages(MungeSumstats::index_tabular(p))
    expect_identical(out, file.path(d, "in.tsv.bgz"))
    expect_false(file.exists(p))
    expect_true(file.exists(file.path(d, "in.tsv.bgz.tbi")))
    expect_identical(readLines(out), io_expected_tsv)
    hit <- Rsamtools::scanTabix(out, param = GenomicRanges::GRanges(
        "2:300-300"))[[1]]
    expect_identical(hit, io_expected_tsv[4])
})

test_that("index_tabular unzips gzip input first and can keep the source", {
    skip_if_not_installed("Rsamtools")
    d <- unit_tempdir()
    p <- file.path(d, "in.tsv.gz")
    con <- gzfile(p, "w")
    writeLines(io_expected_tsv, con)
    close(con)
    out <- suppressMessages(MungeSumstats::index_tabular(p,
                                                         remove_tmp = FALSE))
    expect_identical(out, file.path(d, "in.tsv.bgz"))
    expect_identical(readLines(file.path(d, "in.tsv")), io_expected_tsv)
})

test_that("index_tabular stops on a missing file or column", {
    d <- unit_tempdir()
    expect_error(suppressMessages(
        MungeSumstats::index_tabular(file.path(d, "none.tsv"))),
        "File does not exist")
    p <- file.path(d, "in.tsv")
    writeLines(io_expected_tsv, p)
    expect_error(suppressMessages(
        MungeSumstats::index_tabular(p, chrom_col = "CHROM")),
        "chrom_col not found in file")
    expect_error(suppressMessages(
        MungeSumstats::index_tabular(p, start_col = "POS")),
        "start_col not found in file")
})

test_that("convert_sumstats returns the table, a GRanges or a VRanges", {
    dt <- unit_sumstats()
    expect_identical(MungeSumstats:::convert_sumstats(dt), dt)
    expect_identical(
        MungeSumstats:::convert_sumstats(dt, return_format = "data.table"), dt)
    for (rf in c("GRanges", "gr", "genomicranges")) {
        gr <- suppressMessages(MungeSumstats:::convert_sumstats(
            data.table::copy(dt), return_format = rf))
        expect_s4_class(gr, "GRanges")
        expect_identical(as.character(GenomicRanges::seqnames(gr)),
                         c("1", "1", "2"))
        expect_identical(GenomicRanges::start(gr), c(100L, 200L, 300L))
        expect_identical(GenomicRanges::end(gr), c(100L, 200L, 300L))
        expect_identical(names(GenomicRanges::mcols(gr)),
                         c("SNP", "A1", "A2", "BETA", "SE", "P"))
        expect_identical(gr$BETA, dt$BETA)
    }
    for (rf in c("VRanges", "vr")) {
        vr <- suppressMessages(MungeSumstats:::convert_sumstats(
            data.table::copy(dt), return_format = rf))
        expect_s4_class(vr, "VRanges")
        expect_identical(VariantAnnotation::ref(vr), c("A", "C", "G"))
        expect_identical(VariantAnnotation::alt(vr), c("G", "T", "A"))
        expect_identical(GenomicRanges::start(vr), c(100L, 200L, 300L))
        expect_identical(vr$SNP, dt$SNP)
        expect_identical(vr$P, dt$P)
    }
})

test_that("check_ldsc_format changes nothing unless save_format is LDSC", {
    dt <- unit_sumstats()
    res <- MungeSumstats:::check_ldsc_format(
        dt, save_format = NULL, convert_n_int = FALSE,
        allele_flip_check = FALSE, compute_z = FALSE, compute_n = 0L)
    expect_identical(res, list(save_format = NULL, convert_n_int = FALSE,
                               allele_flip_check = FALSE, compute_z = FALSE))
})

test_that("check_ldsc_format forces the settings LDSC needs", {
    f <- function(dt, compute_n = 0L, compute_z = FALSE) {
        MungeSumstats:::check_ldsc_format(
            dt, save_format = "ldsc", convert_n_int = FALSE,
            allele_flip_check = FALSE, compute_z = compute_z,
            compute_n = compute_n)
    }
    dt <- unit_sumstats(N = c(10L, 20L, 30L))
    expect_message(res <- f(dt), "Setting `compute_z=BETA`")
    expect_identical(res, list(save_format = "ldsc", convert_n_int = TRUE,
                               allele_flip_check = TRUE, compute_z = "BETA"))
    res <- suppressMessages(f(unit_sumstats(SE = NULL, N = 1L)))
    expect_identical(res$compute_z, "P")
    res <- suppressMessages(f(unit_sumstats(Z = 1, N = 1L)))
    expect_identical(res$compute_z, FALSE)
    # Without N a numeric compute_n of 0 stops; a method name is accepted.
    expect_error(suppressMessages(f(unit_sumstats())),
                 "LDSC requires an N column")
    res <- suppressMessages(f(unit_sumstats(), compute_n = "ldsc"))
    expect_identical(res$convert_n_int, TRUE)
    res <- suppressMessages(f(unit_sumstats(), compute_n = 1000))
    expect_identical(res$compute_z, "BETA")
})

test_that("report_summary reports rows, variants, hits and chromosomes", {
    dt <- unit_sumstats(P = c(1e-9, 0.5, 0.5), SNP = c("rs1", "rs1", "rs3"))
    msgs <- testthat::capture_messages(MungeSumstats:::report_summary(dt))
    expect_identical(msgs, paste0(
        "Summary statistics report:\n",
        "   - 3 rows\n",
        "   - 2 unique variants\n",
        "   - 1 genome-wide significant variants (P<5e-8)\n",
        "   - 2 chromosomes\n"))
    msgs <- testthat::capture_messages(
        MungeSumstats:::report_summary(dt, orig_dims = c(4L, 8L)))
    expect_match(msgs, "   - 3 rows (75% of original 4 rows)\n", fixed = TRUE)
})

test_that("report_summary skips missing columns and makes P numeric in place", {
    dt <- data.table::data.table(SNP = sprintf("rs%d", seq_len(1200)),
                                 P = rep("0.5", 1200))
    msgs <- testthat::capture_messages(
        MungeSumstats:::report_summary(dt, orig_dims = c(2400L, 2L)))
    expect_identical(msgs, paste0(
        "Summary statistics report:\n",
        "   - 1,200 rows (50% of original 2,400 rows)\n",
        "   - 1,200 unique variants\n",
        "   - 0 genome-wide significant variants (P<5e-8)\n"))
    expect_identical(dt$P, rep(0.5, 1200))
})

test_that("preview_sumstats prints the head of the written file", {
    d <- unit_tempdir()
    p <- file.path(d, "out.tsv.gz")
    suppressMessages(MungeSumstats::write_sumstats(unit_sumstats(),
                                                   save_path = p))
    msgs <- testthat::capture_messages(
        MungeSumstats:::preview_sumstats(p, nrows = 2L))
    expect_identical(msgs[1],
                     "Successfully finished preparing sumstats file, preview:\n")
    # nrows counts the header line, so two lines show one data row.
    expect_true(any(grepl("rs1", msgs)))
    expect_false(any(grepl("rs2", msgs)))
})

test_that("formatted_example returns the bundled data with standard headers, sorted", {
    path <- system.file("extdata", "eduAttainOkbay.txt",
                        package = "MungeSumstats")
    raw <- utils::read.delim(path, stringsAsFactors = FALSE)
    dt <- MungeSumstats::formatted_example()
    expect_s3_class(dt, "data.table")
    expect_identical(names(dt), c("SNP", "CHR", "BP", "A1", "A2", "FRQ",
                                  "BETA", "SE", "P"))
    expect_identical(nrow(dt), 93L)
    ord <- order(raw$CHR, raw$POS)
    expect_identical(dt$SNP, raw$MarkerName[ord])
    expect_identical(dt$CHR, as.character(raw$CHR[ord]))
    expect_equal(dt$P, raw$Pval[ord])

    expect_message(dt2 <- MungeSumstats::formatted_example(formatted = FALSE),
                   "Setting sorted=FALSE")
    expect_identical(names(dt2), names(raw))
    expect_identical(dt2$MarkerName, raw$MarkerName)

    dt3 <- MungeSumstats::formatted_example(sorted = FALSE)
    expect_identical(dt3$SNP, raw$MarkerName)
})
