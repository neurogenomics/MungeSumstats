# Unit tests for VCF and tabix output: write_sumstats(write_vcf,
# tabix_index) and format_sumstats(write_vcf, tabix_index).

# The VCF that VariantAnnotation::writeVcf makes from unit_sumstats():
# A1 is REF, A2 is ALT, one sample called GWAS, every other column a
# FORMAT field in column order. Lines 2 and 4 carry the date and the
# VariantAnnotation version, so they are matched by pattern.
ext_vcf_lines <- c(
    "##fileformat=VCFv4.1",
    "##fileDate=",
    "##phasing=unphased",
    "##source=VariantAnnotation",
    paste0("##FORMAT=<ID=AD,Number=2,Type=Integer,Description=",
           "\"Allelic depths (number of reads in each observed allele)\">"),
    "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Total read depth\">",
    "##FORMAT=<ID=FT,Number=1,Type=String,Description=\"Variant filters\">",
    "##FORMAT=<ID=SNP,Number=1,Type=String,Description=\".\">",
    "##FORMAT=<ID=BETA,Number=1,Type=Float,Description=\".\">",
    "##FORMAT=<ID=SE,Number=1,Type=Float,Description=\".\">",
    "##FORMAT=<ID=P,Number=1,Type=Float,Description=\".\">",
    "##contig=<ID=1>",
    "##contig=<ID=2>",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tGWAS",
    "1\t100\t.\tA\tG\t.\t.\t.\tSNP:BETA:SE:P\trs1:0.1:0.01:0.01",
    "1\t200\t.\tC\tT\t.\t.\t.\tSNP:BETA:SE:P\trs2:-0.2:0.02:0.02",
    "2\t300\t.\tG\tA\t.\t.\t.\tSNP:BETA:SE:P\trs3:0.3:0.03:0.03"
)

ext_expect_vcf_lines <- function(path) {
    l <- readLines(path)
    expect_length(l, length(ext_vcf_lines))
    expect_match(l[2], "^##fileDate=[0-9]{8}$")
    expect_match(l[4], "^##source=VariantAnnotation [0-9.]+$")
    expect_identical(l[-c(2, 4)], ext_vcf_lines[-c(2, 4)])
}

ext_bgzf_magic <- function(path) {
    con <- file(path, "rb")
    on.exit(close(con))
    h <- readBin(con, "raw", 18)
    identical(h[1:4], as.raw(c(0x1f, 0x8b, 0x08, 0x04))) &&
        identical(rawToChar(h[13:14]), "BC")
}

test_that("write_sumstats writes the three-row VCF header and body", {
    d <- unit_tempdir()
    sp <- file.path(d, "ss.vcf.gz")
    out <- suppressMessages(MungeSumstats::write_sumstats(
        sumstats_dt = unit_sumstats(), save_path = sp, write_vcf = TRUE,
        return_path = TRUE))
    expect_identical(out, sp)
    expect_identical(list.files(d), "ss.vcf.gz")
    expect_true(ext_bgzf_magic(sp))
    ext_expect_vcf_lines(sp)
    # a plain .vcf is written uncompressed with the same lines
    sp2 <- file.path(d, "plain.vcf")
    out2 <- suppressMessages(MungeSumstats::write_sumstats(
        sumstats_dt = unit_sumstats(), save_path = sp2, write_vcf = TRUE,
        return_path = TRUE))
    expect_identical(out2, sp2)
    expect_false(ext_bgzf_magic(sp2))
    ext_expect_vcf_lines(sp2)
})

test_that("write_sumstats sorts rows by CHR and BP before writing a VCF", {
    d <- unit_tempdir()
    shuffled <- unit_sumstats()[c(3, 2, 1)]
    sp <- suppressMessages(MungeSumstats::write_sumstats(
        sumstats_dt = shuffled, save_path = file.path(d, "ss.vcf"),
        write_vcf = TRUE, return_path = TRUE))
    ext_expect_vcf_lines(sp)
})

test_that("write_sumstats with tabix_index writes an indexed .vcf.bgz", {
    skip_if_not_installed("Rsamtools")
    d <- unit_tempdir()
    out <- suppressMessages(MungeSumstats::write_sumstats(
        sumstats_dt = unit_sumstats(), save_path = file.path(d, "ss.vcf.gz"),
        write_vcf = TRUE, tabix_index = TRUE, return_path = TRUE))
    expect_identical(out, file.path(d, "ss.vcf.bgz"))
    expect_identical(sort(list.files(d)), c("ss.vcf.bgz", "ss.vcf.bgz.tbi"))
    ext_expect_vcf_lines(out)
    tbx <- Rsamtools::TabixFile(out)
    hits <- Rsamtools::scanTabix(
        tbx, param = GenomicRanges::GRanges("1", IRanges::IRanges(150, 250)))
    expect_identical(unname(hits[[1]]), ext_vcf_lines[16])
    hits2 <- Rsamtools::scanTabix(
        tbx, param = GenomicRanges::GRanges("2", IRanges::IRanges(1, 1000)))
    expect_identical(unname(hits2[[1]]), ext_vcf_lines[17])
})

test_that("write_sumstats with tabix_index writes an indexed .tsv.bgz", {
    skip_if_not_installed("Rsamtools")
    d <- unit_tempdir()
    out <- suppressMessages(MungeSumstats::write_sumstats(
        sumstats_dt = unit_sumstats()[c(3, 1, 2)],
        save_path = file.path(d, "ss.tsv.gz"), tabix_index = TRUE,
        return_path = TRUE))
    expect_identical(out, file.path(d, "ss.tsv.bgz"))
    expect_identical(sort(list.files(d)), c("ss.tsv.bgz", "ss.tsv.bgz.tbi"))
    expect_true(ext_bgzf_magic(out))
    # the rows are sorted by CHR and BP; the column order is kept
    expected <- c(
        "SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP",
        "rs1\t1\t100\tA\tG\t0.1\t0.01\t0.01",
        "rs2\t1\t200\tC\tT\t-0.2\t0.02\t0.02",
        "rs3\t2\t300\tG\tA\t0.3\t0.03\t0.03")
    expect_identical(readLines(out), expected)
    hits <- Rsamtools::scanTabix(
        Rsamtools::TabixFile(out),
        param = GenomicRanges::GRanges("1", IRanges::IRanges(150, 250)))
    expect_identical(unname(hits[[1]]), expected[3])
})

# ---- format_sumstats: write_vcf and tabix_index ----

test_that("format_sumstats write_vcf writes the VCF and returns the table", {
    skip_without_ref37()
    d <- unit_tempdir()
    out <- unit_format(unit_sumstats(), write_vcf = TRUE,
                       save_path = file.path(d, "ss.tsv.gz"))
    expect_equal(out, unit_sumstats(), ignore_attr = "sorted")
    expect_identical(names(out), names(unit_sumstats()))
    # expect_equal() lets integer BP equal double BP, so classes are checked
    expect_identical(vapply(out, class, ""), vapply(unit_sumstats(), class, ""))
    # check_save_path swaps the suffix for .vcf.bgz; no index without tabix
    expect_identical(list.files(d), "ss.vcf.bgz")
    expect_true(ext_bgzf_magic(file.path(d, "ss.vcf.bgz")))
    ext_expect_vcf_lines(file.path(d, "ss.vcf.bgz"))
    # return_data = FALSE returns the written path
    d2 <- unit_tempdir()
    p <- unit_format(unit_sumstats(), write_vcf = TRUE, return_data = FALSE,
                     save_path = file.path(d2, "ss.vcf.gz"))
    expect_identical(p, file.path(d2, "ss.vcf.bgz"))
    ext_expect_vcf_lines(p)
})

test_that("format_sumstats write_vcf with tabix_index indexes the VCF", {
    skip_without_ref37()
    skip_if_not_installed("Rsamtools")
    d <- unit_tempdir()
    p <- unit_format(unit_sumstats()[c(3, 1, 2)], write_vcf = TRUE,
                     tabix_index = TRUE, return_data = FALSE,
                     save_path = file.path(d, "ss.tsv.gz"))
    expect_identical(p, file.path(d, "ss.vcf.bgz"))
    expect_identical(sort(list.files(d)), c("ss.vcf.bgz", "ss.vcf.bgz.tbi"))
    ext_expect_vcf_lines(p)
    hits <- Rsamtools::scanTabix(
        Rsamtools::TabixFile(p),
        param = GenomicRanges::GRanges("2", IRanges::IRanges(250, 350)))
    expect_identical(unname(hits[[1]]), ext_vcf_lines[17])
})

test_that("format_sumstats tabix_index writes an indexed .tsv.bgz", {
    skip_without_ref37()
    skip_if_not_installed("Rsamtools")
    d <- unit_tempdir()
    msgs <- testthat::capture_messages(suppressWarnings(
        out <- unit_format(unit_sumstats()[c(3, 1, 2)], tabix_index = TRUE,
                           sort_coordinates = FALSE,
                           save_path = file.path(d, "ss.tsv.gz"),
                           quiet = FALSE)))
    expect_true(any(grepl("Setting `sort_coordinates=TRUE`", msgs,
                          fixed = TRUE)))
    expect_identical(sort(list.files(d)), c("ss.tsv.bgz", "ss.tsv.bgz.tbi"))
    # the returned and the written rows are sorted by CHR and BP
    expect_equal(out, unit_sumstats(), ignore_attr = "sorted")
    expect_identical(vapply(out, class, ""), vapply(unit_sumstats(), class, ""))
    expected <- c(
        "SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP",
        "rs1\t1\t100\tA\tG\t0.1\t0.01\t0.01",
        "rs2\t1\t200\tC\tT\t-0.2\t0.02\t0.02",
        "rs3\t2\t300\tG\tA\t0.3\t0.03\t0.03")
    expect_identical(readLines(file.path(d, "ss.tsv.bgz")), expected)
    hits <- Rsamtools::scanTabix(
        Rsamtools::TabixFile(file.path(d, "ss.tsv.bgz")),
        param = GenomicRanges::GRanges("1", IRanges::IRanges(1, 150)))
    expect_identical(unname(hits[[1]]), expected[2])
})

test_that("format_sumstats defaults write a plain .tsv.gz without index", {
    skip_without_ref37()
    d <- unit_tempdir()
    unit_format(unit_sumstats(), save_path = file.path(d, "ss.tsv.gz"))
    expect_identical(list.files(d), "ss.tsv.gz")
    expect_false(ext_bgzf_magic(file.path(d, "ss.tsv.gz")))
    expect_identical(readLines(file.path(d, "ss.tsv.gz")), c(
        "SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP",
        "rs1\t1\t100\tA\tG\t0.1\t0.01\t0.01",
        "rs2\t1\t200\tC\tT\t-0.2\t0.02\t0.02",
        "rs3\t2\t300\tG\tA\t0.3\t0.03\t0.03"))
})
