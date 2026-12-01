# Unit tests for the duplicate checks, called directly: check_dup_snp,
# check_dup_bp and check_dup_row. Each check keys the table, so the rows it
# returns come back in key order; the tests pin that order.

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

qc_dup_snp_input <- function() {
    data.table::data.table(SNP = c("rs2", "rs1", "rs1", "rs3", "rs3"),
                           CHR = "1",
                           BP = c(200L, 100L, 150L, 300L, 300L),
                           A1 = c("A", "A", "A", "AT", "AT"),
                           A2 = "G")
}

qc_dup_snp <- function(dt, dir = NULL, indels = TRUE, bi = TRUE,
                       check_dups = TRUE) {
    qc_capture(MungeSumstats:::check_dup_snp(
        dt, indels = indels, path = "", log_folder_ind = !is.null(dir),
        check_save_out = if (is.null(dir)) NULL else qc_cso(dir),
        tabix_index = FALSE, nThread = 1, log_files = list(),
        bi_allelic_filter = bi, check_dups = check_dups))
}

test_that("check_dup_snp keeps the first row of each RSID, indels aside", {
    d <- unit_tempdir()
    out <- qc_dup_snp(qc_dup_snp_input(), dir = d)
    expect_contains(out$messages, c(
        "Checking for duplicate SNPs from SNP ID.\n",
        paste0("1 RSIDs are duplicated in the sumstats file. These ",
               "duplicates will be removed\n")))
    expect_match(out$messages, "^Found 2 Indels. These won't be checked",
                 all = FALSE)
    # Non-indels in SNP order, then the indel rows untouched.
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs1", "rs2", "rs3", "rs3"),
                                CHR = "1",
                                BP = c(100L, 200L, 300L, 300L),
                                A1 = c("A", "A", "AT", "AT"),
                                A2 = "G"))
    expect_identical(sort(list.files(d)), "dup_snp_id.tsv.gz")
    expect_identical(qc_read_log(d, "dup_snp_id"),
                     data.frame(SNP = "rs1", CHR = "1", BP = "150", A1 = "A",
                                A2 = "G"))
})

test_that("check_dup_snp with indels = FALSE dedupes indels by RSID too", {
    out <- qc_dup_snp(qc_dup_snp_input(), indels = FALSE)
    expect_contains(out$messages, paste0(
        "2 RSIDs are duplicated in the sumstats file. These duplicates ",
        "will be removed\n"))
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs1", "rs2", "rs3"), CHR = "1",
                                BP = c(100L, 200L, 300L),
                                A1 = c("A", "A", "AT"), A2 = "G"))
})

test_that("check_dup_snp does nothing without bi_allelic_filter or check_dups", {
    for (args in list(list(bi = FALSE), list(check_dups = FALSE))) {
        out <- do.call(qc_dup_snp, c(list(qc_dup_snp_input()), args))
        expect_identical(out$messages, character())
        expect_identical(as.data.frame(out$value$sumstats_dt),
                         as.data.frame(qc_dup_snp_input()))
    }
})

qc_dup_bp_input <- function() {
    data.table::data.table(SNP = paste0("rs", 1:5),
                           CHR = c("1", "1", "2", "1", "1"),
                           BP = c(100L, 100L, 100L, 100L, 50L),
                           A1 = c("A", "C", "G", "AT", "A"),
                           A2 = "G")
}

qc_dup_bp <- function(dt, dir = NULL, indels = TRUE, bi = TRUE,
                      check_dups = TRUE) {
    qc_capture(MungeSumstats:::check_dup_bp(
        dt, bi_allelic_filter = bi, check_dups = check_dups, indels = indels,
        path = "", log_folder_ind = !is.null(dir),
        check_save_out = if (is.null(dir)) NULL else qc_cso(dir),
        tabix_index = FALSE, nThread = 1, log_files = list()))
}

test_that("check_dup_bp keeps the first row at each CHR:BP, indels aside", {
    d <- unit_tempdir()
    out <- qc_dup_bp(qc_dup_bp_input(), dir = d)
    expect_contains(out$messages, c(
        "Checking for SNPs with duplicated base-pair positions.\n",
        paste0("1 base-pair positions are duplicated in the sumstats file. ",
               "These duplicates will be removed.\n")))
    # Keyed on BP then CHR; rs2 repeats 1:100 and goes; the indel rs4 is
    # appended after.
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs5", "rs1", "rs3", "rs4"),
                                CHR = c("1", "1", "2", "1"),
                                BP = c(50L, 100L, 100L, 100L),
                                A1 = c("A", "A", "G", "AT"), A2 = "G"))
    expect_identical(sort(list.files(d)), "dup_base_pair_position.tsv.gz")
    expect_identical(qc_read_log(d, "dup_base_pair_position"),
                     data.frame(SNP = "rs2", CHR = "1", BP = "100", A1 = "C",
                                A2 = "G"))
})

test_that("check_dup_bp with indels = FALSE dedupes indels by position too", {
    d <- unit_tempdir()
    out <- qc_dup_bp(qc_dup_bp_input(), dir = d, indels = FALSE)
    expect_contains(out$messages, paste0(
        "2 base-pair positions are duplicated in the sumstats file. ",
        "These duplicates will be removed.\n"))
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs5", "rs1", "rs3"),
                                CHR = c("1", "1", "2"),
                                BP = c(50L, 100L, 100L),
                                A1 = c("A", "A", "G"), A2 = "G"))
    expect_identical(qc_read_log(d, "dup_base_pair_position"),
                     data.frame(SNP = c("rs2", "rs4"), CHR = "1",
                                BP = "100", A1 = c("C", "AT"), A2 = "G"))
})

qc_dup_row_input <- function() {
    data.table::data.table(SNP = c("rs2", "rs1", "rs1"), CHR = "1",
                           BP = c(200L, 100L, 100L), A1 = "A", A2 = "G",
                           P = c(0.1, 0.2, 0.3))
}

test_that("check_dup_bp without bi_allelic_filter runs the row check", {
    d <- unit_tempdir()
    out <- qc_dup_bp(qc_dup_row_input(), dir = d, bi = FALSE)
    expect_contains(out$messages, c(
        "Checking for duplicated rows.\n",
        "1 sumstat rows are duplicated. These duplicates will be removed.\n"))
    # Rows count as duplicates on SNP, CHR, BP, A1 and A2 alone, so the
    # second rs1 goes although its P differs.
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs1", "rs2"), CHR = "1",
                                BP = c(100L, 200L), A1 = "A", A2 = "G",
                                P = c(0.2, 0.1)))
    expect_identical(sort(list.files(d)), "dup_row.tsv.gz")
    expect_identical(qc_read_log(d, "dup_row"),
                     data.frame(SNP = "rs1", CHR = "1", BP = "100", A1 = "A",
                                A2 = "G", P = "0.3"))
})

test_that("check_dup_row with check_dups = FALSE keeps rows but sorts them", {
    out <- qc_capture(MungeSumstats:::check_dup_row(
        qc_dup_row_input(), check_dups = FALSE, path = "",
        log_folder_ind = FALSE, check_save_out = NULL, tabix_index = FALSE,
        nThread = 1, log_files = list()))
    expect_identical(out$messages, "Checking for duplicated rows.\n")
    # The key is set before check_dups is read, so the order changes.
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs1", "rs1", "rs2"), CHR = "1",
                                BP = c(100L, 100L, 200L), A1 = "A",
                                A2 = "G", P = c(0.2, 0.3, 0.1)))
})

test_that("check_dup_row uses every column when an allele column is missing", {
    dt <- data.table::data.table(SNP = c("rs1", "rs1", "rs1"),
                                 CHR = "1", BP = 100L, A1 = "A",
                                 P = c(0.2, 0.3, 0.2))
    out <- qc_capture(MungeSumstats:::check_dup_row(
        dt, check_dups = TRUE, path = "", log_folder_ind = FALSE,
        check_save_out = NULL, tabix_index = FALSE, nThread = 1,
        log_files = list()))
    expect_contains(out$messages, paste0(
        "1 sumstat rows are duplicated. These duplicates will be removed.\n"))
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = "rs1", CHR = "1", BP = 100L, A1 = "A",
                                P = c(0.2, 0.3)))
})
