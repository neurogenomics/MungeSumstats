# Unit tests for the row filters that need no reference genome, called
# directly: INFO, FRQ, SE, zero effects, N outliers, N rounding, indels,
# strand-ambiguous alleles and the FRQ/MAF check. Each filter is checked for
# the rows it drops, its message with the count, and its dropped-row log.

qc_capture <- function(expr) {
    msgs <- character()
    value <- withCallingHandlers(expr, message = function(m) {
        msgs <<- c(msgs, conditionMessage(m))
        invokeRestart("muffleMessage")
    })
    list(value = value, messages = msgs)
}

# What format_sumstats passes as check_save_out for a .tsv.gz save_path.
qc_cso <- function(dir) {
    list(log_folder = dir, extension = ".tsv.gz", sep = "\t")
}

# A log file read back with every column as text.
qc_read_log <- function(dir, name) {
    as.data.frame(data.table::fread(file.path(dir, paste0(name, ".tsv.gz")),
                                    colClasses = "character"))
}

qc_as_text <- function(df) {
    df[] <- lapply(df, as.character)
    df
}

#### INFO ####

test_that("check_info_score drops INFO below the threshold and logs them", {
    d <- unit_tempdir()
    dt <- data.table::data.table(SNP = paste0("rs", 1:4),
                                 INFO = c(0.95, 0.5, 0.9, 0.2))
    out <- qc_capture(MungeSumstats:::check_info_score(
        dt, INFO_filter = 0.9, log_folder_ind = TRUE,
        check_save_out = qc_cso(d), tabix_index = FALSE, nThread = 1,
        log_files = list()))
    expect_contains(out$messages, c(
        "Filtering SNPs based on INFO score.\n",
        "2 SNPs are below the INFO threshold of 0.9 and will be removed.\n"))
    # INFO equal to the threshold is kept.
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs1", "rs3"), INFO = c(0.95, 0.9)))
    expect_identical(sort(list.files(d)), "info_filter.tsv.gz")
    expect_identical(names(out$value$log_files), "info_filter")
    expect_identical(out$value$log_files$info_filter,
                     paste0(d, "/info_filter.tsv.gz"))
    expect_identical(qc_read_log(d, "info_filter"),
                     data.frame(SNP = c("rs2", "rs4"), INFO = c("0.5", "0.2")))
})

test_that("check_info_score writes no log without log_folder_ind", {
    d <- unit_tempdir()
    dt <- data.table::data.table(SNP = paste0("rs", 1:3),
                                 INFO = c(0.95, 0.5, 0.9))
    out <- qc_capture(MungeSumstats:::check_info_score(
        dt, INFO_filter = 0.9, log_folder_ind = FALSE,
        check_save_out = qc_cso(d), tabix_index = FALSE, nThread = 1,
        log_files = list()))
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs1", "rs3"), INFO = c(0.95, 0.9)))
    expect_identical(list.files(d), character())
    expect_identical(out$value$log_files, list())
})

test_that("check_info_score skips with INFO_filter = 0, no INFO or none low", {
    dt <- data.table::data.table(SNP = paste0("rs", 1:2), INFO = c(0.1, 0.5))
    out <- qc_capture(MungeSumstats:::check_info_score(
        dt, INFO_filter = 0, log_folder_ind = FALSE, check_save_out = NULL,
        tabix_index = FALSE, nThread = 1, log_files = list()))
    expect_identical(out$messages,
                     "INFO_filter==0. Skipping INFO score filtering step.\n")
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = paste0("rs", 1:2), INFO = c(0.1, 0.5)))

    dt <- data.table::data.table(SNP = "rs1", P = 0.5)
    out <- qc_capture(MungeSumstats:::check_info_score(
        dt, INFO_filter = 0.9, log_folder_ind = FALSE, check_save_out = NULL,
        tabix_index = FALSE, nThread = 1, log_files = list()))
    expect_identical(out$messages, paste0(
        "INFO column not available. Skipping INFO score filtering step.\n"))

    dt <- data.table::data.table(SNP = paste0("rs", 1:2), INFO = c(0.9, 1))
    out <- qc_capture(MungeSumstats:::check_info_score(
        dt, INFO_filter = 0.9, log_folder_ind = FALSE, check_save_out = NULL,
        tabix_index = FALSE, nThread = 1, log_files = list()))
    expect_identical(out$messages, c("Filtering SNPs based on INFO score.\n",
                                     "All rows have INFO>=0.9\n"))
    expect_identical(nrow(out$value$sumstats_dt), 2L)
})

test_that("check_info_score keeps NA INFO when no row is below the threshold", {
    # NA INFO is not counted as below the threshold. With no row below it,
    # the table comes back whole, NA rows included.
    dt <- data.table::data.table(SNP = paste0("rs", 1:3),
                                 INFO = c(0.95, NA, NA))
    out <- qc_capture(MungeSumstats:::check_info_score(
        dt, INFO_filter = 0.9, log_folder_ind = FALSE, check_save_out = NULL,
        tabix_index = FALSE, nThread = 1, log_files = list()))
    expect_contains(out$messages, "All rows have INFO>=0.9\n")
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = paste0("rs", 1:3),
                                INFO = c(0.95, NA, NA)))
})

test_that("check_info_score_log names a second log info_filter_2", {
    d <- unit_tempdir()
    dt <- data.table::data.table(SNP = paste0("rs", 1:2), INFO = c(0.95, 0.5))
    out <- qc_capture(MungeSumstats:::check_info_score_log(
        sumstats_dt = dt,
        log_files = list(info_filter = "elsewhere"),
        INFO_filter = 0.9, check_save_out = qc_cso(d), tabix_index = FALSE,
        nThread = 1))
    expect_identical(names(out$value$log_files),
                     c("info_filter", "info_filter_2"))
    expect_identical(sort(list.files(d)), "info_filter_2.tsv.gz")
    expect_identical(qc_read_log(d, "info_filter_2"),
                     data.frame(SNP = "rs2", INFO = "0.5"))
    # The log step itself drops nothing.
    expect_identical(nrow(out$value$sumstats_dt), 2L)
})

test_that("get_unique_name_log_file counts up from _2", {
    f <- MungeSumstats:::get_unique_name_log_file
    expect_identical(f("dup_row", list()), "dup_row")
    expect_identical(f("dup_row", list(dup_row = 1)), "dup_row_2")
    expect_identical(f("dup_row", list(dup_row = 1, dup_row_2 = 1)),
                     "dup_row_3")
})

#### FRQ ####

test_that("check_frq drops FRQ below FRQ_filter and logs them", {
    d <- unit_tempdir()
    dt <- data.table::data.table(SNP = paste0("rs", 1:4),
                                 FRQ = c(0.3, 0.01, 0.05, 0.2))
    out <- qc_capture(MungeSumstats:::check_frq(
        dt, path = "", FRQ_filter = 0.05, log_folder_ind = TRUE,
        check_save_out = qc_cso(d), tabix_index = FALSE, nThread = 1,
        log_files = list()))
    expect_contains(out$messages, c(
        "Filtering SNPs based on FRQ.\n",
        "1 SNPs are below the FRQ threshold of 0.05 and will be removed.\n"))
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs1", "rs3", "rs4"),
                                FRQ = c(0.3, 0.05, 0.2)))
    expect_identical(sort(list.files(d)), "frq_filter.tsv.gz")
    expect_identical(qc_read_log(d, "frq_filter"),
                     data.frame(SNP = "rs2", FRQ = "0.01"))
})

test_that("check_frq with FRQ_filter = 0 does nothing and says nothing", {
    dt <- data.table::data.table(SNP = paste0("rs", 1:2), FRQ = c(0, 0.01))
    out <- qc_capture(MungeSumstats:::check_frq(
        dt, path = "", FRQ_filter = 0, log_folder_ind = TRUE,
        check_save_out = NULL, tabix_index = FALSE, nThread = 1,
        log_files = list()))
    expect_identical(out$messages, character())
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = paste0("rs", 1:2), FRQ = c(0, 0.01)))
})

#### SE ####

test_that("check_pos_se drops SE <= 0 and logs them as se_neg", {
    d <- unit_tempdir()
    dt <- data.table::data.table(SNP = paste0("rs", 1:4),
                                 SE = c(0.1, 0, -0.2, 0.3))
    out <- qc_capture(MungeSumstats:::check_pos_se(
        dt, path = "", pos_se = TRUE, log_folder_ind = TRUE,
        imputation_ind = FALSE, check_save_out = qc_cso(d),
        tabix_index = FALSE, nThread = 1, log_files = list(),
        impute_se = FALSE))
    expect_contains(out$messages, c(
        "Filtering SNPs, ensuring SE>0.\n",
        "2 SNPs have SE values <= 0 and will be removed\n"))
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs1", "rs4"), SE = c(0.1, 0.3)))
    expect_identical(sort(list.files(d)), "se_neg.tsv.gz")
    expect_identical(qc_read_log(d, "se_neg"),
                     data.frame(SNP = c("rs2", "rs3"), SE = c("0", "-0.2")))
})

test_that("check_pos_se with pos_se = FALSE keeps SE <= 0", {
    dt <- data.table::data.table(SNP = paste0("rs", 1:2), SE = c(0, -0.2))
    out <- qc_capture(MungeSumstats:::check_pos_se(
        dt, path = "", pos_se = FALSE, log_folder_ind = FALSE,
        imputation_ind = FALSE, check_save_out = NULL, tabix_index = FALSE,
        nThread = 1, log_files = list(), impute_se = FALSE))
    expect_identical(out$messages, character())
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = paste0("rs", 1:2), SE = c(0, -0.2)))
})

test_that("check_pos_se imputes SE from BETA and P only when asked", {
    beta <- c(0.1, -0.2)
    p <- c(0.01, 0.2)
    dt <- data.table::data.table(SNP = c("rs1", "rs2"), BETA = beta, P = p)
    out <- qc_capture(MungeSumstats:::check_pos_se(
        dt, path = "", pos_se = TRUE, log_folder_ind = FALSE,
        imputation_ind = TRUE, check_save_out = NULL, tabix_index = FALSE,
        nThread = 1, log_files = list(), impute_se = TRUE))
    res <- as.data.frame(out$value$sumstats_dt)
    expect_identical(names(res), c("SNP", "BETA", "P", "SE", "IMPUTATION_SE"))
    expect_equal(res$SE, abs(beta / stats::qnorm(p / 2)), tolerance = 1e-12)
    expect_identical(res$IMPUTATION_SE, c(TRUE, TRUE))

    dt <- data.table::data.table(SNP = c("rs1", "rs2"), BETA = beta, P = p)
    out <- qc_capture(MungeSumstats:::check_pos_se(
        dt, path = "", pos_se = TRUE, log_folder_ind = FALSE,
        imputation_ind = TRUE, check_save_out = NULL, tabix_index = FALSE,
        nThread = 1, log_files = list(), impute_se = FALSE))
    expect_identical(out$messages, paste0(
        "SE is not present but can be imputed with BETA & P. ",
        "Set impute_se=TRUE and rerun to do this.\n"))
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs1", "rs2"), BETA = beta, P = p))
})

test_that("check_pos_se imputes SE from BETA and Z without P", {
    dt <- data.table::data.table(SNP = c("rs1", "rs2"), BETA = c(0.2, -0.3),
                                 Z = c(2, -3))
    out <- qc_capture(MungeSumstats:::check_pos_se(
        dt, path = "", pos_se = TRUE, log_folder_ind = FALSE,
        imputation_ind = FALSE, check_save_out = NULL, tabix_index = FALSE,
        nThread = 1, log_files = list(), impute_se = TRUE))
    expect_equal(as.data.frame(out$value$sumstats_dt),
                 data.frame(SNP = c("rs1", "rs2"), BETA = c(0.2, -0.3),
                            Z = c(2, -3), SE = c(0.2 / 2, -0.3 / -3)),
                 tolerance = 1e-12)
})

#### Effect columns ####

test_that("check_effect_columns_nonzero drops a zero in any effect column", {
    d <- unit_tempdir()
    dt <- data.table::data.table(SNP = paste0("rs", 1:4),
                                 BETA = c("0.1", "0", "-0.2", "0.3"),
                                 OR = c(1.1, 1, 0, 1.3))
    out <- qc_capture(MungeSumstats:::check_effect_columns_nonzero(
        dt, path = "", effect_columns_nonzero = TRUE, log_folder_ind = TRUE,
        check_save_out = qc_cso(d), tabix_index = FALSE, nThread = 1,
        log_files = list()))
    expect_contains(out$messages, c(
        "Filtering effect columns, ensuring none equal 0.\n",
        "2 SNPs have effect values = 0 and will be removed\n"))
    # Text BETA is made numeric.
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs1", "rs4"), BETA = c(0.1, 0.3),
                                OR = c(1.1, 1.3)))
    expect_identical(sort(list.files(d)), "effect_col_zero.tsv.gz")
    expect_identical(qc_read_log(d, "effect_col_zero"),
                     data.frame(SNP = c("rs2", "rs3"), BETA = c("0", "-0.2"),
                                OR = c("1", "0")))
})

test_that("check_effect_columns_nonzero = FALSE keeps zero effects", {
    dt <- data.table::data.table(SNP = paste0("rs", 1:2), BETA = c(0, 0.1))
    out <- qc_capture(MungeSumstats:::check_effect_columns_nonzero(
        dt, path = "", effect_columns_nonzero = FALSE, log_folder_ind = FALSE,
        check_save_out = NULL, tabix_index = FALSE, nThread = 1,
        log_files = list()))
    expect_identical(out$messages, character())
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = paste0("rs", 1:2), BETA = c(0, 0.1)))
})

#### N ####

test_that("check_n_num drops N above N_std sd and keeps NA N by default", {
    d <- unit_tempdir()
    n <- c(100L, 100L, 100L, 100L, 1000L, NA)
    # mean 280 and sd 402.5 over the five known N, so the cut-off is 682.5.
    expect_true(1000 > mean(n, na.rm = TRUE) + sd(n, na.rm = TRUE))
    expect_true(100 < mean(n, na.rm = TRUE) + sd(n, na.rm = TRUE))
    dt <- data.table::data.table(SNP = paste0("rs", 1:6), N = n)
    out <- qc_capture(MungeSumstats:::check_n_num(
        dt, path = "", N_std = 1, N_dropNA = FALSE, log_folder_ind = TRUE,
        check_save_out = qc_cso(d), tabix_index = FALSE, nThread = 1,
        log_files = list()))
    expect_contains(out$messages, c(
        "Ensuring all SNPs have N<1 std dev above mean.\n",
        paste0("1 SNPs have N values 1 standard deviations above the mean ",
               "and will be removed\n")))
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = paste0("rs", c(1:4, 6)),
                                N = c(100L, 100L, 100L, 100L, NA)))
    expect_identical(sort(list.files(d)), "n_large.tsv.gz")
    expect_identical(qc_read_log(d, "n_large"),
                     data.frame(SNP = "rs5", N = "1000"))
})

test_that("check_n_num with N_dropNA = TRUE also drops NA N and logs n_null", {
    d <- unit_tempdir()
    dt <- data.table::data.table(SNP = paste0("rs", 1:6),
                                 N = c(100L, 100L, 100L, 100L, 1000L, NA))
    out <- qc_capture(MungeSumstats:::check_n_num(
        dt, path = "", N_std = 1, N_dropNA = TRUE, log_folder_ind = TRUE,
        check_save_out = qc_cso(d), tabix_index = FALSE, nThread = 1,
        log_files = list()))
    expect_contains(out$messages, c(
        "Removing rows where is.na(N)\n",
        "1 SNPs have N values that are NA and will be removed.\n"))
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = paste0("rs", 1:4), N = rep(100L, 4)))
    expect_identical(sort(list.files(d)),
                     c("n_large.tsv.gz", "n_null.tsv.gz"))
    expect_identical(names(out$value$log_files), c("n_large", "n_null"))
    n_null <- data.table::fread(file.path(d, "n_null.tsv.gz"))
    expect_identical(n_null$SNP, "rs6")
    expect_true(is.na(n_null$N))
})

test_that("check_n_num keeps every row when no N is far above the mean", {
    dt <- data.table::data.table(SNP = paste0("rs", 1:3),
                                 N = c(100L, 110L, 120L))
    out <- qc_capture(MungeSumstats:::check_n_num(
        dt, path = "", N_std = 5, N_dropNA = FALSE, log_folder_ind = FALSE,
        check_save_out = NULL, tabix_index = FALSE, nThread = 1,
        log_files = list()))
    expect_identical(out$messages,
                     "Ensuring all SNPs have N<5 std dev above mean.\n")
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = paste0("rs", 1:3),
                                N = c(100L, 110L, 120L)))
})

test_that("check_n_int rounds N and flags the rows it changed", {
    dt <- data.table::data.table(SNP = paste0("rs", 1:4),
                                 N = c(10.4, 10.6, 11, NA))
    out <- qc_capture(MungeSumstats:::check_n_int(
        dt, path = "", convert_n_int = TRUE, imputation_ind = TRUE))
    expect_identical(out$messages, c(
        "Ensuring that the N column is all integers.\n",
        paste0("The sumstats N column is not all integers, this could ",
               "effect downstream analysis. These will be converted to ",
               "integers.\n")))
    # N stays double; NA stays NA and is not flagged.
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = paste0("rs", 1:4),
                                N = c(10, 11, 11, NA),
                                convert_n_integer = c(TRUE, TRUE, NA, NA)))
})

test_that("check_n_int handles text N, convert_n_int = FALSE and integer N", {
    dt <- data.table::data.table(SNP = c("rs1", "rs2"), N = c("12.7", "3"))
    out <- qc_capture(MungeSumstats:::check_n_int(
        dt, path = "", convert_n_int = TRUE, imputation_ind = FALSE))
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs1", "rs2"), N = c(13, 3)))

    dt <- data.table::data.table(SNP = c("rs1", "rs2"), N = c(10.4, 3))
    out <- qc_capture(MungeSumstats:::check_n_int(
        dt, path = "", convert_n_int = FALSE, imputation_ind = TRUE))
    expect_identical(out$messages, paste0(
        "The sumstats N column is not all integers, this could effect ",
        "downstream analysis.These will NOT be converted to integers.\n"))
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs1", "rs2"), N = c(10.4, 3)))

    dt <- data.table::data.table(SNP = c("rs1", "rs2"), N = c(10L, 3L))
    out <- qc_capture(MungeSumstats:::check_n_int(
        dt, path = "", convert_n_int = TRUE, imputation_ind = TRUE))
    expect_identical(out$messages, character())
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs1", "rs2"), N = c(10L, 3L)))
})

#### Indels ####

test_that("check_drop_indels drops rows with a multi-base allele and logs them", {
    d <- unit_tempdir()
    dt <- data.table::data.table(SNP = paste0("rs", 1:4),
                                 A1 = c("A", "AT", "G", "C"),
                                 A2 = c("G", "A", "CTT", "T"))
    out <- qc_capture(MungeSumstats:::check_drop_indels(
        dt, drop_indels = TRUE, path = "", log_folder_ind = TRUE,
        check_save_out = qc_cso(d), tabix_index = FALSE, nThread = 1,
        log_files = list()))
    expect_contains(out$messages, paste0(
        "Found 2 Indels. These will be removed from the sumstats. ",
        "\nWARNING If you want to keep Indels, set the drop_indel param to ",
        "FALSE & rerun MungeSumstats::format_sumstats()\n"))
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs1", "rs4"), A1 = c("A", "C"),
                                A2 = c("G", "T")))
    expect_identical(sort(list.files(d)), "indel.tsv.gz")
    expect_identical(qc_read_log(d, "indel"),
                     data.frame(SNP = c("rs2", "rs3"), A1 = c("AT", "G"),
                                A2 = c("A", "CTT")))
})

test_that("check_drop_indels = FALSE keeps indels", {
    dt <- data.table::data.table(SNP = paste0("rs", 1:2), A1 = c("A", "AT"),
                                 A2 = c("G", "A"))
    out <- qc_capture(MungeSumstats:::check_drop_indels(
        dt, drop_indels = FALSE, path = "", log_folder_ind = TRUE,
        check_save_out = NULL, tabix_index = FALSE, nThread = 1,
        log_files = list()))
    expect_identical(out$messages, character())
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = paste0("rs", 1:2), A1 = c("A", "AT"),
                                A2 = c("G", "A")))
})

#### Strand-ambiguous ####

test_that("check_strand_ambiguous drops A/T and C/G pairs and logs them", {
    d <- unit_tempdir()
    dt <- data.table::data.table(SNP = c("rs6", "rs1", "rs2", "rs3", "rs4",
                                         "rs5"),
                                 A1 = c("C", "A", "C", "A", "G", "T"),
                                 A2 = c("T", "T", "G", "G", "C", "A"))
    out <- qc_capture(MungeSumstats:::check_strand_ambiguous(
        dt, path = "", ref_genome = "GRCh37", strand_ambig_filter = TRUE,
        log_folder_ind = TRUE, check_save_out = qc_cso(d),
        tabix_index = FALSE, nThread = 1, log_files = list()))
    expect_contains(out$messages, c(
        "Checking for strand ambiguous SNPs.\n",
        paste0("4 SNPs are strand-ambiguous alleles including 2 A/T and ",
               "2 C/G ambiguous SNPs. These will be removed\n")))
    # The table is keyed on SNP, so the rows left come back in SNP order.
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs3", "rs6"), A1 = c("A", "C"),
                                A2 = c("G", "T")))
    expect_identical(sort(list.files(d)), "snp_strand_ambiguous.tsv.gz")
    # Log order: the A/T SNPs, then the C/G SNPs, each in input order.
    expect_identical(qc_read_log(d, "snp_strand_ambiguous"),
                     data.frame(SNP = c("rs1", "rs5", "rs2", "rs4"),
                                A1 = c("A", "T", "C", "G"),
                                A2 = c("T", "A", "G", "C")))
})

test_that("check_strand_ambiguous = FALSE keeps the rows in input order", {
    dt <- data.table::data.table(SNP = c("rs2", "rs1"), A1 = c("A", "C"),
                                 A2 = c("T", "G"))
    out <- qc_capture(MungeSumstats:::check_strand_ambiguous(
        dt, path = "", ref_genome = "GRCh37", strand_ambig_filter = FALSE,
        log_folder_ind = FALSE, check_save_out = NULL, tabix_index = FALSE,
        nThread = 1, log_files = list()))
    expect_identical(out$messages, character())
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs2", "rs1"), A1 = c("A", "C"),
                                A2 = c("T", "G")))
})

#### FRQ as MAF ####

test_that("check_frq_maf renames FRQ only when frq_is_maf = FALSE", {
    dt <- data.table::data.table(SNP = paste0("rs", 1:3),
                                 FRQ = c(0.6, 0.2, 0.7))
    out <- qc_capture(MungeSumstats:::check_frq_maf(dt, frq_is_maf = FALSE))
    expect_match(out$messages[1],
                 "^2 SNPs \\(66.7%\\) have FRQ values > 0.5. ")
    expect_match(out$messages[2], "^As frq_is_maf=FALSE, the FRQ column")
    expect_identical(as.data.frame(out$value),
                     data.frame(SNP = paste0("rs", 1:3),
                                MAJOR_ALLELE_FRQ = c(0.6, 0.2, 0.7)))

    dt <- data.table::data.table(SNP = paste0("rs", 1:3),
                                 FRQ = c(0.6, 0.2, 0.7))
    out <- qc_capture(MungeSumstats:::check_frq_maf(dt, frq_is_maf = TRUE))
    expect_match(out$messages[2], "^As frq_is_maf=TRUE, the FRQ column")
    expect_identical(as.data.frame(out$value),
                     data.frame(SNP = paste0("rs", 1:3),
                                FRQ = c(0.6, 0.2, 0.7)))

    # FRQ = 0.5 is not above 0.5, so nothing is said or renamed.
    dt <- data.table::data.table(SNP = "rs1", FRQ = 0.5)
    out <- qc_capture(MungeSumstats:::check_frq_maf(dt, frq_is_maf = FALSE))
    expect_identical(out$messages, character())
    expect_identical(names(out$value), c("SNP", "FRQ"))
})
