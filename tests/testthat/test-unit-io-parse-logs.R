# Unit tests for parse_logs and the parse_* helpers behind it, on log text
# built by hand in the format format_sumstats writes.

io_log_lines <- c(
    "Parsing 'ES' data column.",
    "Summary statistics report:",
    "   - 1,500 rows",
    "   - 1,400 unique variants",
    "   - 12 genome-wide significant variants (P<5e-8)",
    "   - 22 chromosomes",
    "Inferred genome build: GRCh37",
    "7 SNP IDs are not correctly formatted. These will be corrected from the reference genome.",
    "There are 46 SNPs where A1 doesn't match the reference genome.",
    "These will be flipped with their effect columns.",
    "3 SNPs are below the INFO threshold of 0.9 and will be removed.",
    "1,005 SNPs are not on the reference genome. These will be corrected from the reference genome.",
    "There are 4 SNPs where neither A1 nor A2 match the reference genome. These will be removed.",
    "11 base-pair positions are duplicated in the sumstats file. These duplicates will be removed.",
    "5 SNPs are on chromosomes X, Y, MT and will be removed.",
    "2 SNPs are non-biallelic. These will be removed.",
    "8 p-values are <=5e-324 which LDSC/MAGMA may not be able to handle. These will be converted to 0.",
    "6 p-values are >1 which LDSC/MAGMA may not be able to handle. These will be converted to 1.",
    "9 p-values are <0 which LDSC/MAGMA may not be able to handle. These will be converted to 0.",
    "67 SNPs (72%) have FRQ values > 0.5. Conventionally the FRQ column is intended to show the minor/effect allele frequency.",
    "Summary statistics report:",
    "   - 1,200 rows (80% of original 1,500 rows)",
    "   - 1,150 unique variants",
    "   - 10 genome-wide significant variants (P<5e-8)",
    "   - 21 chromosomes",
    "Done munging in 0.256 minutes."
)

test_that("each parse_ helper reads its field from a log", {
    l <- io_log_lines
    expect_identical(MungeSumstats:::parse_idStandard(l), "ES")
    expect_identical(MungeSumstats:::parse_time(l), 0.256)
    expect_identical(MungeSumstats:::parse_genome_build(l), "GRCh37")
    expect_identical(MungeSumstats:::parse_snps_not_formatted(l), 7L)
    expect_identical(MungeSumstats:::parse_flipped(l), 46L)
    expect_identical(MungeSumstats:::parse_dropped_INFO(l), 3L)
    expect_identical(MungeSumstats:::parse_dropped_nonRef(l), 1005L)
    expect_identical(MungeSumstats:::parse_dropped_nonA1A2(l), 4L)
    expect_identical(MungeSumstats:::parse_dropped_duplicates(l), 11L)
    expect_identical(MungeSumstats:::parse_dropped_chrom(l), 5L)
    expect_identical(MungeSumstats:::parse_dropped_nonBiallelic(l), 2L)
    expect_identical(MungeSumstats:::parse_pval_small(l), 8L)
    expect_identical(MungeSumstats:::parse_pval_large(l), 6L)
    expect_identical(MungeSumstats:::parse_pval_neg(l), 9L)
    expect_identical(MungeSumstats:::parse_snps_freq_05(l), 67L)
    expect_identical(MungeSumstats:::parse_snps_freq_05(l, percent = TRUE), 72)
})

test_that("parse_report reads the first and the second report", {
    l <- io_log_lines
    f <- MungeSumstats:::parse_report
    expect_identical(f(l, entry = 1, line = 1), 1500L)
    expect_identical(f(l, entry = 1, line = 2), 1400L)
    expect_identical(f(l, entry = 1, line = 3), 12L)
    expect_identical(f(l, entry = 1, line = 4), 22L)
    expect_identical(f(l, entry = -1, line = 1), 1200L)
    expect_identical(f(l, entry = -1, line = 2), 1150L)
    expect_identical(f(l, entry = -1, line = 3), 10L)
    expect_identical(f(l, entry = -1, line = 4), 21L)
    # With one report only, the end values are NA.
    one <- l[1:6]
    expect_identical(f(one, entry = 1, line = 1), 1500L)
    expect_identical(f(one, entry = -1, line = 1), NA)
})

test_that("parse_ helpers return NA when their line is absent", {
    l <- c("Reading header.", "Checking for missing data.")
    for (fn in c("parse_idStandard", "parse_time", "parse_genome_build",
                 "parse_snps_not_formatted", "parse_flipped",
                 "parse_dropped_INFO", "parse_dropped_nonRef",
                 "parse_dropped_nonA1A2", "parse_dropped_duplicates",
                 "parse_dropped_chrom", "parse_pval_small",
                 "parse_pval_large", "parse_pval_neg",
                 "parse_snps_freq_05")) {
        f <- utils::getFromNamespace(fn, "MungeSumstats")
        expect_identical(f(l), NA, info = fn)
    }
    # parse_dropped_nonBiallelic has no early return, so its NA is integer.
    expect_identical(MungeSumstats:::parse_dropped_nonBiallelic(l),
                     NA_integer_)
})

test_that("parse_logs builds one row per log file with an ID from the folder", {
    d <- unit_tempdir()
    dir.create(file.path(d, "studyA", "logs"), recursive = TRUE)
    dir.create(file.path(d, "studyB", "logs"), recursive = TRUE)
    fa <- file.path(d, "studyA", "logs", "studyA_log_msg.txt")
    fb <- file.path(d, "studyB", "logs", "studyB_log_msg.txt")
    writeLines(io_log_lines, fa)
    writeLines(c("Summary statistics report:", "   - 10 rows",
                 "   - 10 unique variants",
                 "   - 0 genome-wide significant variants (P<5e-8)",
                 "   - 1 chromosomes",
                 "Done munging in 1.5 minutes."), fb)
    # A file that does not match the pattern is ignored.
    writeLines("x", file.path(d, "studyA", "logs", "other.txt"))

    expect_message(res <- MungeSumstats::parse_logs(save_dir = d),
                   "Parsing info from 2 log file\\(s\\)")
    data.table::setorderv(res, "id")
    expect_identical(names(res), c(
        "id", "id_standard", "time",
        "rows_start", "snps_start", "sig_snps_start", "chroms_start",
        "rows_end", "snps_end", "sig_snps_end", "chroms_end",
        "build_inferred", "snps_flipped", "snps_notFormatted",
        "snps_frq05", "snps_frq05Percent",
        "snps_dropped_INFO", "snps_dropped_nonRef", "snps_dropped_nonA1A2",
        "snps_dropped_duplicates", "snps_dropped_chrom",
        "snps_dropped_nonBiallelic",
        "snps_pval_small", "snps_pval_large", "snps_pval_neg",
        "log_path"))
    expect_identical(res$id, c("studyA", "studyB"))
    expect_identical(res$id_standard, c("ES", NA))
    expect_identical(res$time, c(0.256, 1.5))
    expect_identical(res$rows_start, c(1500L, 10L))
    expect_identical(res$snps_start, c(1400L, 10L))
    expect_identical(res$sig_snps_start, c(12L, 0L))
    expect_identical(res$chroms_start, c(22L, 1L))
    expect_identical(res$rows_end, c(1200L, NA))
    expect_identical(res$snps_end, c(1150L, NA))
    expect_identical(res$sig_snps_end, c(10L, NA))
    expect_identical(res$chroms_end, c(21L, NA))
    expect_identical(res$build_inferred, c("GRCh37", NA))
    expect_identical(res$snps_flipped, c(46L, NA))
    expect_identical(res$snps_notFormatted, c(7L, NA))
    expect_identical(res$snps_frq05, c(67L, NA))
    expect_identical(res$snps_frq05Percent, c(72, NA))
    expect_identical(res$snps_dropped_INFO, c(3L, NA))
    expect_identical(res$snps_dropped_nonRef, c(1005L, NA))
    expect_identical(res$snps_dropped_nonA1A2, c(4L, NA))
    expect_identical(res$snps_dropped_duplicates, c(11L, NA))
    expect_identical(res$snps_dropped_chrom, c(5L, NA))
    expect_identical(res$snps_dropped_nonBiallelic, c(2L, NA))
    expect_identical(res$snps_pval_small, c(8L, NA))
    expect_identical(res$snps_pval_large, c(6L, NA))
    expect_identical(res$snps_pval_neg, c(9L, NA))
    expect_identical(res$log_path, c(fa, fb))
})

test_that("parse_logs takes a pattern and returns an empty table for no files", {
    d <- unit_tempdir()
    dir.create(file.path(d, "s1", "logs"), recursive = TRUE)
    f <- file.path(d, "s1", "logs", "run.log")
    writeLines(io_log_lines, f)
    res <- MungeSumstats::parse_logs(save_dir = d, pattern = "\\.log$",
                                     verbose = FALSE)
    expect_identical(nrow(res), 1L)
    expect_identical(res$id, "s1")
    expect_identical(res$rows_end, 1200L)

    empty <- unit_tempdir()
    res <- MungeSumstats::parse_logs(save_dir = empty, verbose = FALSE)
    expect_identical(nrow(res), 0L)
})
