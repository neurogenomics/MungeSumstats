# Unit tests for the p-value checks that need no reference genome:
# check_small_p_val and check_range_p_val, called directly.

qc_capture <- function(expr) {
    msgs <- character()
    value <- withCallingHandlers(expr, message = function(m) {
        msgs <<- c(msgs, conditionMessage(m))
        invokeRestart("muffleMessage")
    })
    list(value = value, messages = msgs)
}

test_that("check_small_p_val sets P <= 5e-324 to 0 and flags only that row", {
    dt <- data.table::data.table(SNP = paste0("rs", 1:4),
                                 P = c(5e-324, 0.01, 0, NA))
    out <- qc_capture(MungeSumstats:::check_small_p_val(
        dt, convert_small_p = TRUE, imputation_ind = TRUE))
    # P = 0 and NA are not counted: only 5e-324 is in (0, 5e-324].
    expect_identical(out$messages, paste0(
        "1 p-values are <=5e-324 which LDSC/MAGMA may not be able to ",
        "handle. These will be converted to 0.\n"))
    expected <- data.frame(SNP = paste0("rs", 1:4),
                           P = c(0, 0.01, 0, NA),
                           convert_small_p_0 = c(TRUE, NA, NA, NA))
    expect_identical(as.data.frame(out$value$sumstats_dt), expected)
})

test_that("check_small_p_val without imputation_ind adds no column", {
    dt <- data.table::data.table(SNP = c("rs1", "rs2"), P = c(5e-324, 0.5))
    out <- qc_capture(MungeSumstats:::check_small_p_val(
        dt, convert_small_p = TRUE, imputation_ind = FALSE))
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs1", "rs2"), P = c(0, 0.5)))
})

test_that("check_small_p_val with convert_small_p = FALSE keeps the value", {
    dt <- data.table::data.table(SNP = c("rs1", "rs2"), P = c(5e-324, 0.5))
    out <- qc_capture(MungeSumstats:::check_small_p_val(
        dt, convert_small_p = FALSE, imputation_ind = TRUE))
    expect_identical(out$messages, paste0(
        "1 p-values are <=5e-324 which LDSC/MAGMA may not be able to ",
        "handle. These will NOT be converted.\n"))
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs1", "rs2"), P = c(5e-324, 0.5)))
})

test_that("check_small_p_val sets text P below the double range to 0", {
    dt <- data.table::data.table(SNP = c("rs1", "rs2", "rs3"),
                                 P = c("1e-400", "0.5", "0"))
    out <- qc_capture(MungeSumstats:::check_small_p_val(
        dt, convert_small_p = FALSE, imputation_ind = TRUE))
    expect_length(out$messages, 1)
    expect_match(out$messages, "^1 p-values are below ~4.9e-324")
    # Text P becomes numeric; the literal "0" is not counted as underflow.
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs1", "rs2", "rs3"),
                                P = c(0, 0.5, 0),
                                convert_small_p_0 = c(TRUE, NA, NA)))
})

test_that("check_small_p_val leaves a table without P untouched", {
    dt <- data.table::data.table(SNP = "rs1", BETA = 0.1)
    out <- qc_capture(MungeSumstats:::check_small_p_val(
        dt, convert_small_p = TRUE, imputation_ind = TRUE))
    expect_identical(out$messages, character())
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = "rs1", BETA = 0.1))
})

test_that("check_range_p_val sets P > 1 to 1 and P < 0 to 0 with flags", {
    dt <- data.table::data.table(SNP = paste0("rs", 1:5),
                                 P = c(1.5, -0.1, 0.5, NA, 1))
    out <- qc_capture(MungeSumstats:::check_range_p_val(
        dt, convert_large_p = TRUE, convert_neg_p = TRUE,
        imputation_ind = TRUE))
    expect_identical(out$messages, c(
        paste0("1 p-values are >1 which LDSC/MAGMA may not be able to ",
               "handle. These will be converted to 1.\n"),
        paste0("1 p-values are <0 which LDSC/MAGMA may not be able to ",
               "handle. These will be converted to 0.\n")))
    # NA P is neither counted nor changed; P = 1 is in range.
    expected <- data.frame(SNP = paste0("rs", 1:5),
                           P = c(1, 0, 0.5, NA, 1),
                           convert_large_p_1 = c(TRUE, NA, NA, NA, NA),
                           convert_neg_p_0 = c(NA, TRUE, NA, NA, NA))
    expect_identical(as.data.frame(out$value$sumstats_dt), expected)
})

test_that("check_range_p_val with both conversions off keeps the values", {
    dt <- data.table::data.table(SNP = paste0("rs", 1:3),
                                 P = c(1.5, -0.1, 0.5))
    out <- qc_capture(MungeSumstats:::check_range_p_val(
        dt, convert_large_p = FALSE, convert_neg_p = FALSE,
        imputation_ind = TRUE))
    expect_identical(out$messages, c(
        paste0("1 p-values are >1 which LDSC/MAGMA may not be able to ",
               "handle. These will NOT be converted.\n"),
        paste0("1 p-values are <0 which LDSC/MAGMA may not be able to ",
               "handle. These will NOT be converted.\n")))
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = paste0("rs", 1:3),
                                P = c(1.5, -0.1, 0.5)))
})

test_that("check_range_p_val converts one side only when asked", {
    dt <- data.table::data.table(SNP = paste0("rs", 1:3),
                                 P = c(1.5, -0.1, 0.5))
    out <- qc_capture(MungeSumstats:::check_range_p_val(
        dt, convert_large_p = FALSE, convert_neg_p = TRUE,
        imputation_ind = FALSE))
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = paste0("rs", 1:3),
                                P = c(1.5, 0, 0.5)))
    dt <- data.table::data.table(SNP = paste0("rs", 1:3),
                                 P = c(1.5, -0.1, 0.5))
    out <- qc_capture(MungeSumstats:::check_range_p_val(
        dt, convert_large_p = TRUE, convert_neg_p = FALSE,
        imputation_ind = FALSE))
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = paste0("rs", 1:3),
                                P = c(1, -0.1, 0.5)))
})

test_that("check_range_p_val makes text P numeric even when all in range", {
    dt <- data.table::data.table(SNP = c("rs1", "rs2"), P = c("0.5", "1"))
    out <- qc_capture(MungeSumstats:::check_range_p_val(
        dt, convert_large_p = TRUE, convert_neg_p = TRUE,
        imputation_ind = TRUE))
    expect_identical(out$messages, character())
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs1", "rs2"), P = c(0.5, 1)))
})
