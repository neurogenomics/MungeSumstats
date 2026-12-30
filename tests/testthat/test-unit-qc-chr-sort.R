# Unit tests for CHR standardisation, the BP range check and coordinate
# sorting, called directly: check_chr, check_bp_range, sort_coords,
# sort_coords_datatable and sort_coord_genomicranges.

qc_capture <- function(expr) {
    msgs <- character()
    value <- withCallingHandlers(expr, message = function(m) {
        msgs <<- c(msgs, conditionMessage(m))
        invokeRestart("muffleMessage")
    })
    list(value = value, messages = msgs)
}

qc_cso <- function(dir) {
    list(log_folder = dir, extension = ".tsv.gz", sep = "\t")
}

qc_read_log <- function(dir, name) {
    as.data.frame(data.table::fread(file.path(dir, paste0(name, ".tsv.gz")),
                                    colClasses = "character"))
}

qc_chr_input <- function() {
    data.table::data.table(
        SNP = paste0("rs", 1:8),
        CHR = c("chr1", "23", "24", "M", "chrx", "6_ssto_hap7", "2", "ch10"))
}

test_that("check_chr standardises names and drops X, Y, MT by default", {
    d <- unit_tempdir()
    out <- qc_capture(MungeSumstats:::check_chr(
        qc_chr_input(), log_files = list(), check_save_out = qc_cso(d),
        rmv_chr = c("X", "Y", "MT"), nThread = 1, log_folder_ind = TRUE))
    expect_contains(out$messages, c(
        "Removing 1 SNPs with nonstandard CHR entries.\n",
        "4 SNPs are on chromosomes X, Y, MT and will be removed.\n"))
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs1", "rs7", "rs8"),
                                CHR = c("1", "2", "10")))
    expect_identical(sort(list.files(d)), "chr_excl.tsv.gz")
    # The log holds the dropped rows in input order, CHR already renamed.
    expect_identical(qc_read_log(d, "chr_excl"),
                     data.frame(SNP = paste0("rs", 2:6),
                                CHR = c("X", "Y", "MT", "X", "6_SSTO_HAP7")))
})

test_that("check_chr with rmv_chr = NULL drops only nonstandard names", {
    d <- unit_tempdir()
    out <- qc_capture(MungeSumstats:::check_chr(
        qc_chr_input(), log_files = list(), check_save_out = qc_cso(d),
        rmv_chr = NULL, nThread = 1, log_folder_ind = TRUE))
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = paste0("rs", c(1:5, 7, 8)),
                                CHR = c("1", "X", "Y", "MT", "X", "2", "10")))
    expect_identical(qc_read_log(d, "chr_excl"),
                     data.frame(SNP = "rs6", CHR = "6_SSTO_HAP7"))
})

test_that("check_chr drops the chromosomes named in rmv_chr", {
    out <- qc_capture(MungeSumstats:::check_chr(
        qc_chr_input(), log_files = list(), check_save_out = NULL,
        rmv_chr = c("1", "X"), nThread = 1, log_folder_ind = FALSE))
    expect_contains(out$messages,
                    "3 SNPs are on chromosomes 1, X and will be removed.\n")
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = paste0("rs", c(3, 4, 7, 8)),
                                CHR = c("Y", "MT", "2", "10")))
})

test_that("check_chr turns integer CHR into text and writes no empty log", {
    d <- unit_tempdir()
    dt <- data.table::data.table(SNP = c("rs1", "rs2"), CHR = c(1L, 22L))
    out <- qc_capture(MungeSumstats:::check_chr(
        dt, log_files = list(), check_save_out = qc_cso(d),
        rmv_chr = c("X", "Y", "MT"), nThread = 1, log_folder_ind = TRUE))
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs1", "rs2"), CHR = c("1", "22")))
    expect_identical(list.files(d), character())
    expect_identical(out$value$log_files, list())
})

qc_sort_input <- function() {
    data.table::data.table(SNP = paste0("rs", 1:7),
                           CHR = c("10", "2", "X", "1", "2", "1", "10"),
                           BP = c(5, 3, 1, 7, 3, 7, 2))
}

test_that("sort_coords orders CHR 1, 2, 10, X and keeps ties in input order", {
    out <- qc_capture(MungeSumstats:::sort_coords(qc_sort_input()))
    expect_identical(out$messages, "Sorting coordinates with 'data.table'.\n")
    # By hand: chr1 BP 7 (rs4, rs6 tie), chr2 BP 3 (rs2, rs5 tie),
    # chr10 BP 2 then 5, then X.
    expect_identical(as.data.frame(out$value),
                     data.frame(SNP = paste0("rs", c(4, 6, 2, 5, 7, 1, 3)),
                                CHR = c("1", "1", "2", "2", "10", "10", "X"),
                                BP = c(7L, 7L, 3L, 3L, 2L, 5L, 1L)))
})

test_that("sort_coords upper-cases x, y and mt and maps 23 to X", {
    dt <- data.table::data.table(SNP = paste0("rs", 1:4),
                                 CHR = c("mt", "x", "23", "y"),
                                 BP = c(1L, 2L, 1L, 1L))
    out <- qc_capture(MungeSumstats:::sort_coords(dt))
    expect_identical(as.data.frame(out$value),
                     data.frame(SNP = c("rs3", "rs2", "rs4", "rs1"),
                                CHR = c("X", "X", "Y", "MT"),
                                BP = c(1L, 2L, 1L, 1L)))
})

test_that("sort_coords with sort_coordinates = FALSE changes nothing", {
    out <- qc_capture(MungeSumstats:::sort_coords(qc_sort_input(),
                                                  sort_coordinates = FALSE))
    expect_identical(out$messages, character())
    # BP stays double: only the sort makes it integer.
    expect_identical(as.data.frame(out$value),
                     as.data.frame(qc_sort_input()))
})

test_that("sort_coords_datatable leaves CHR an ordered factor", {
    res <- MungeSumstats:::sort_coords_datatable(qc_sort_input())
    expect_identical(levels(res$CHR), c("1", "2", "10", "X"))
    expect_true(is.ordered(res$CHR))
    expect_identical(res$SNP, paste0("rs", c(4, 6, 2, 5, 7, 1, 3)))
    expect_error(MungeSumstats:::sort_coords_datatable(qc_sort_input(),
                                                       chr_col = "chrom"),
                 "chr_col must be in colnames")
})

test_that("sort_coords with GenomicRanges gives the same order", {
    out <- qc_capture(MungeSumstats:::sort_coords(
        qc_sort_input(), sort_method = "GenomicRanges"))
    # pins the current output: CHR and BP move to the front.
    expect_identical(as.data.frame(out$value),
                     data.frame(CHR = c("1", "1", "2", "2", "10", "10", "X"),
                                BP = c(7L, 7L, 3L, 3L, 2L, 5L, 1L),
                                SNP = paste0("rs", c(4, 6, 2, 5, 7, 1, 3))))
})

test_that("check_bp_range drops BP outside 1 to the GRCh37 length and logs it", {
    skip_without_ref37()
    d <- unit_tempdir()
    # GRCh37 lengths: chr1 249,250,621 and chrX 155,270,560.
    dt <- data.table::data.table(
        SNP = paste0("rs", 1:5),
        CHR = c("1", "1", "1", "chrX", "foo"),
        BP = c(0L, 249250621L, 249250622L, 155270561L, 5L))
    out <- qc_capture(MungeSumstats:::check_bp_range(
        dt, path = "", ref_genome = "GRCh37", log_folder_ind = TRUE,
        imputation_ind = FALSE, check_save_out = qc_cso(d),
        tabix_index = FALSE, nThread = 1, log_files = list()))
    expect_contains(out$messages, paste0(
        "3 SNPs have been removed as their BP column is not in the range ",
        "of 1 to the length of the chromosome\n"))
    # An unknown CHR is kept for later steps.
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs2", "rs5"), CHR = c("1", "foo"),
                                BP = c(249250621L, 5L)))
    expect_identical(sort(list.files(d)), "bad_bp.tsv.gz")
    # pins the current output: the log carries the helper column chr_max.
    expect_identical(qc_read_log(d, "bad_bp"),
                     data.frame(SNP = c("rs1", "rs3", "rs4"),
                                CHR = c("1", "1", "chrX"),
                                BP = c("0", "249250622", "155270561"),
                                chr_max = c("249250621", "249250621",
                                            "155270560")))
})
