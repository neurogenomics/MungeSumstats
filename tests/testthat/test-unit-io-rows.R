# Unit tests for the checks that drop rows before the reference steps:
# check_miss_data (and its missing_data log), check_row_snp and
# check_signed_col (and its beta_na log). None needs a reference package.

io_save_out <- function(dir, extension = ".tsv.gz", sep = "\t") {
    list(log_folder = dir, extension = extension, sep = sep)
}

io_miss_dt <- function() {
    data.table::data.table(
        SNP = c("rs1", "rs2", "rs3", "rs4"),
        CHR = c("1", "1", NA, "2"),
        BP = c(100L, 200L, 300L, 400L),
        A1 = c("A", "C", "G", "T"),
        A2 = c("G", "T", "A", "C"),
        BETA = c(0.1, NA, 0.3, 0.4),
        P = c(0.1, 0.2, 0.3, 0.4),
        INFO = c(NA, 0.9, 0.9, 0.9),
        IMPUTATION_SNP = c(TRUE, NA, NA, NA),
        flipped = c(NA, TRUE, NA, NA)
    )
}

io_default_na_cols <- c("SNP", "CHR", "BP", "A1", "A2", "FRQ", "BETA", "Z",
                        "OR", "LOG_ODDS", "SIGNED_SUMSTAT", "SE", "P", "N")

io_miss <- function(dt, drop_na_cols, log_folder_ind = FALSE, dir = NULL,
                    log_files = list()) {
    MungeSumstats:::check_miss_data(
        sumstats_dt = dt, path = "", log_folder_ind = log_folder_ind,
        check_save_out = io_save_out(dir), tabix_index = FALSE, nThread = 1,
        log_files = log_files, drop_na_cols = drop_na_cols)
}

test_that("check_miss_data drops rows with NA in the listed columns only", {
    dt <- io_miss_dt()
    expect_message(
        res <- io_miss(dt, io_default_na_cols),
        "WARNING: 2 rows in sumstats file are missing data and will be removed.")
    # rs2 (NA BETA) and rs3 (NA CHR) go; rs1 keeps its NA INFO.
    expect_identical(res$sumstats_dt, io_miss_dt()[c(1, 4)])
    expect_identical(res$log_files, list())
})

test_that("check_miss_data with drop_na_cols = NULL checks every column but the flags", {
    res <- suppressMessages(io_miss(io_miss_dt(), NULL))
    # rs1 now goes for its NA INFO; IMPUTATION_ and flipped are ignored.
    expect_identical(res$sumstats_dt, io_miss_dt()[4])
})

test_that("check_miss_data writes the dropped rows to missing_data", {
    d <- unit_tempdir()
    res <- suppressMessages(io_miss(io_miss_dt(), c("BETA"),
                                    log_folder_ind = TRUE, dir = d,
                                    log_files = list(missing_data = "old")))
    expect_identical(res$sumstats_dt, io_miss_dt()[-2])
    log_path <- file.path(d, "missing_data_2.tsv.gz")
    expect_identical(res$log_files,
                     list(missing_data = "old", missing_data_2 = log_path))
    expect_identical(
        readLines(log_path),
        c("SNP\tCHR\tBP\tA1\tA2\tBETA\tP\tINFO\tIMPUTATION_SNP\tflipped",
          "rs2\t1\t200\tC\tT\tNA\t0.2\t0.9\tNA\tTRUE"))
})

test_that("check_miss_data writes a csv log with empty NA fields", {
    d <- unit_tempdir()
    dt <- data.table::data.table(SNP = c("rs1", "rs2"), P = c(NA, 0.5))
    res <- suppressMessages(MungeSumstats:::check_miss_data(
        sumstats_dt = dt, path = "", log_folder_ind = TRUE,
        check_save_out = io_save_out(d, ".csv", ","), tabix_index = FALSE,
        nThread = 1, log_files = list(), drop_na_cols = "P"))
    expect_identical(readLines(file.path(d, "missing_data.csv")),
                     c("SNP,P", "rs1,"))
})

test_that("check_miss_data leaves a complete table alone", {
    dt <- io_miss_dt()[c(1, 4)]
    res <- suppressMessages(io_miss(data.table::copy(dt), io_default_na_cols))
    expect_identical(res, list(sumstats_dt = dt, log_files = list()))
})

test_that("check_miss_data skips the check when no listed column is present", {
    dt <- data.table::data.table(SNP = c("rs1", "rs2"), P = c(NA, 0.5))
    expect_message(
        res <- io_miss(data.table::copy(dt), c("FOO", "BAR")),
        "None of the inputted columns:\nFOO BAR\nTo be checked for missing data were found")
    expect_identical(res, list(sumstats_dt = dt, log_files = list()))
})

test_that("check_miss_data stops when every row goes", {
    dt <- data.table::data.table(SNP = c("rs1", "rs2"), P = c(NA, NA))
    expect_error(suppressMessages(io_miss(dt, "P")),
                 "All SNPs have been filtered out")
})

io_row_snp <- function(dt, log_folder_ind = FALSE, dir = NULL) {
    MungeSumstats:::check_row_snp(
        sumstats_dt = dt, path = "", log_folder_ind = log_folder_ind,
        check_save_out = io_save_out(dir), tabix_index = FALSE, nThread = 1,
        log_files = list())
}

test_that("check_row_snp drops IDs that do not start with rs and logs them", {
    d <- unit_tempdir()
    dt <- data.table::data.table(SNP = c("rs1", "1:100", "RS3", "rs4"),
                                 P = c(0.1, 0.2, 0.3, 0.4))
    expect_message(
        res <- io_row_snp(dt, log_folder_ind = TRUE, dir = d),
        "^2 SNPs \\(inferred as RSIDs\\) don't start with 'rs' and will be removed")
    expect_identical(res$sumstats_dt, data.table::data.table(
        SNP = c("rs1", "rs4"), P = c(0.1, 0.4)))
    log_path <- file.path(d, "snp_missing_rs.tsv.gz")
    expect_identical(res$log_files, list(snp_missing_rs = log_path))
    expect_identical(readLines(log_path),
                     c("SNP\tP", "1:100\t0.2", "RS3\t0.3"))
})

test_that("check_row_snp stops when no ID starts with rs and passes clean tables", {
    dt <- data.table::data.table(SNP = c("1:100", "x"), P = c(0.1, 0.2))
    expect_error(io_row_snp(dt), "No SNPs \\(inferred as RSIDs\\)")
    dt <- data.table::data.table(SNP = c("rs1", "rs2"), P = c(0.1, 0.2))
    expect_silent(res <- io_row_snp(data.table::copy(dt)))
    expect_identical(res, list(sumstats_dt = dt, log_files = list()))
})

io_signed <- function(dt, impute_beta = FALSE, imputation_ind = FALSE,
                      log_folder_ind = FALSE, dir = NULL) {
    MungeSumstats:::check_signed_col(
        sumstats_dt = dt, impute_beta = impute_beta,
        log_folder_ind = log_folder_ind, rsids = NULL,
        imputation_ind = imputation_ind, check_save_out = io_save_out(dir),
        tabix_index = FALSE, log_files = list(), nThread = 1)
}

test_that("check_signed_col leaves a table with BETA alone, NA included", {
    dt <- data.table::data.table(SNP = c("rs1", "rs2"), BETA = c(NA, 1))
    expect_silent(res <- io_signed(data.table::copy(dt), impute_beta = TRUE))
    expect_identical(res, list(sumstats_dt = dt, rsids = NULL,
                               log_files = list()))
})

test_that("check_signed_col stops without any signed column", {
    dt <- data.table::data.table(SNP = "rs1", P = 0.1, SE = 1)
    expect_error(io_signed(dt),
                 "cannot find a column name representing signed statistic")
})

test_that("check_signed_col accepts Z, SIGNED_SUMSTAT or LOG_ODDS without imputing", {
    for (col in c("Z", "SIGNED_SUMSTAT")) {
        dt <- data.table::data.table(SNP = "rs1", x = 1)
        data.table::setnames(dt, "x", col)
        expect_silent(res <- io_signed(data.table::copy(dt)))
        expect_identical(res$sumstats_dt, dt, info = col)
    }
    dt <- data.table::data.table(SNP = "rs1", LOG_ODDS = 1)
    expect_message(res <- io_signed(data.table::copy(dt)),
                   "BETA is not present but can be imputed with LOG_ODDS")
    expect_identical(res$sumstats_dt, dt)
})

test_that("check_signed_col says OR could give BETA but leaves it", {
    dt <- data.table::data.table(SNP = c("rs1", "rs2"), OR = c(2, NA))
    expect_message(
        res <- io_signed(data.table::copy(dt)),
        "BETA is not present but can be imputed with OR. Set impute_beta=TRUE")
    expect_identical(res$sumstats_dt, dt)
})

test_that("check_signed_col imputes BETA as log(OR) and drops NA rows to beta_na", {
    d <- unit_tempdir()
    dt <- data.table::data.table(SNP = c("rs1", "rs2", "rs3"),
                                 OR = c(2, NA, 0.5), Z = c(1, 2, 3),
                                 SE = c(1, 1, 1))
    expect_message(
        res <- io_signed(dt, impute_beta = TRUE, imputation_ind = TRUE,
                         log_folder_ind = TRUE, dir = d),
        "Deriving BETA from OR")
    expect_identical(res$sumstats_dt, data.table::data.table(
        SNP = c("rs1", "rs3"), OR = c(2, 0.5), Z = c(1, 3), SE = c(1, 1),
        BETA = log(c(2, 0.5)), IMPUTATION_BETA = TRUE))
    log_path <- file.path(d, "beta_na.tsv.gz")
    expect_identical(res$log_files, list(beta_na = log_path))
    expect_identical(readLines(log_path),
                     c("SNP\tOR\tZ\tSE\tBETA", "rs2\tNA\t2\t1\tNA"))
})

test_that("check_signed_col imputes BETA from LOG_ODDS, then from Z and SE", {
    dt <- data.table::data.table(SNP = "rs1", LOG_ODDS = 0.7, Z = 2, SE = 3)
    res <- suppressMessages(io_signed(dt, impute_beta = TRUE))
    expect_identical(res$sumstats_dt, data.table::data.table(
        SNP = "rs1", LOG_ODDS = 0.7, Z = 2, SE = 3, BETA = 0.7))
    dt <- data.table::data.table(SNP = c("rs1", "rs2"), Z = c(2, -1),
                                 SE = c(3, 0.5))
    expect_message(res <- io_signed(dt, impute_beta = TRUE),
                   "Deriving BETA from Z and SE")
    expect_identical(res$sumstats_dt, data.table::data.table(
        SNP = c("rs1", "rs2"), Z = c(2, -1), SE = c(3, 0.5),
        BETA = c(6, -0.5)))
    # Without imputation_ind no flag column is added.
    expect_false("IMPUTATION_BETA" %in% names(res$sumstats_dt))
})
