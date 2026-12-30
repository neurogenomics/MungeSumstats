# Unit tests for Z-score and sample-size computation, called directly:
# check_zscore, compute_nsize, compute_sample_size(_n/_neff), and the
# effect/frequency header combinations of get_eff_frq_allele_combns.
# Expected values come from reference formulas written here.

qc_capture <- function(expr) {
    msgs <- character()
    value <- withCallingHandlers(expr, message = function(m) {
        msgs <<- c(msgs, conditionMessage(m))
        invokeRestart("muffleMessage")
    })
    list(value = value, messages = msgs)
}

qc_z_input <- function(...) {
    data.table::data.table(SNP = paste0("rs", 1:3),
                           BETA = c(0.1, -0.2, 0.3),
                           SE = c(0.05, 0.1, 0.2),
                           P = c(0.04, 0.05, 0.5), ...)
}

qc_zscore <- function(dt, compute_z, force_new_z = FALSE,
                      imputation_ind = FALSE) {
    qc_capture(MungeSumstats:::check_zscore(
        dt, imputation_ind = imputation_ind, compute_z = compute_z,
        force_new_z = force_new_z, mapping_file = NULL))
}

test_that("check_zscore with compute_z = 'BETA' gives Z = BETA / SE", {
    out <- qc_zscore(qc_z_input(), compute_z = "BETA", imputation_ind = TRUE)
    expect_identical(out$messages, paste0(
        "Computing Z-score from BETA and SE using formula: `BETA/SE`\n"))
    res <- as.data.frame(out$value$sumstats_dt)
    expect_identical(names(res), c("SNP", "BETA", "SE", "P", "Z",
                                   "IMPUTATION_z_score_beta_se"))
    expect_equal(res$Z, c(0.1 / 0.05, -0.2 / 0.1, 0.3 / 0.2),
                 tolerance = 1e-12)
    expect_identical(res$IMPUTATION_z_score_beta_se, rep(TRUE, 3))
})

test_that("check_zscore with compute_z = 'P' uses the two-sided normal", {
    out <- qc_zscore(qc_z_input(), compute_z = "P", imputation_ind = TRUE)
    res <- as.data.frame(out$value$sumstats_dt)
    expect_identical(names(res), c("SNP", "BETA", "SE", "P", "Z",
                                   "IMPUTATION_z_score_p"))
    p <- c(0.04, 0.05, 0.5)
    beta <- c(0.1, -0.2, 0.3)
    expect_equal(res$Z, stats::qnorm(p / 2, lower.tail = FALSE) * sign(beta),
                 tolerance = 1e-10)
    expect_identical(res$IMPUTATION_z_score_p, rep(TRUE, 3))
    # compute_z = TRUE takes the P route as well.
    out_true <- qc_zscore(qc_z_input(), compute_z = TRUE)
    expect_equal(out_true$value$sumstats_dt$Z, res$Z, tolerance = 1e-12)
    expect_identical(names(out_true$value$sumstats_dt),
                     c("SNP", "BETA", "SE", "P", "Z"))
})

test_that("check_zscore sets P = 0 to 1e-300 before the P route", {
    dt <- qc_z_input()
    dt[, P := c(0, 0.05, 0.5)]
    out <- qc_zscore(dt, compute_z = "P", imputation_ind = TRUE)
    expect_contains(out$messages, paste0(
        "Found 1 p-values equal to 0. These should not be present and ",
        "indicate a rounding issue in your pipeline. Replacing these with ",
        "1e-300.\n"))
    res <- out$value$sumstats_dt
    expect_identical(res$P, c(1e-300, 0.05, 0.5))
    expect_identical(res$IMPUTATION_p_for_zero, c(TRUE, NA, NA))
    expect_equal(res$Z[1], stats::qnorm(1e-300 / 2, lower.tail = FALSE),
                 tolerance = 1e-10)
})

test_that("check_zscore keeps an existing Z unless force_new_z", {
    out <- qc_zscore(qc_z_input(Z = c(9, 9, 9)), compute_z = "BETA")
    expect_identical(out$messages, "Keeping existing Z-score column.\n")
    expect_identical(out$value$sumstats_dt$Z, c(9, 9, 9))

    out <- qc_zscore(qc_z_input(Z = c(9, 9, 9)), compute_z = "BETA",
                     force_new_z = TRUE)
    expect_equal(out$value$sumstats_dt$Z, c(2, -2, 1.5), tolerance = 1e-12)
    expect_identical(names(out$value$sumstats_dt),
                     c("SNP", "BETA", "SE", "P", "Z"))
})

test_that("check_zscore with compute_z = FALSE adds nothing", {
    out <- qc_zscore(qc_z_input(), compute_z = FALSE, imputation_ind = TRUE)
    expect_identical(out$messages, character())
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     as.data.frame(qc_z_input()))
})

test_that("check_zscore with compute_z = 'BETA' stops without SE", {
    dt <- qc_z_input()
    dt[, SE := NULL]
    expect_error(qc_zscore(dt, compute_z = "BETA"),
                 "Can't compute Z-score from BETA and SE")
})

#### Sample size ####

qc_n_input <- function(...) {
    data.table::data.table(SNP = paste0("rs", 1:3),
                           N_CAS = c(100L, 200L, 300L),
                           N_CON = c(900L, 800L, 300L), ...)
}

# Reference formulas, written out from the LDSC, GIANT and METAL methods.
qc_neff <- function(cas, con, method) {
    n <- cas + con
    switch(method,
           ldsc = {
               p <- cas / n
               as.integer(n * p / mean(p[n == max(n)]))
           },
           giant = as.integer(2 / (1 / cas + 1 / con)),
           metal = as.integer(4 / (1 / cas + 1 / con)),
           sum = as.integer(n))
}

test_that("compute_nsize gives Neff by the LDSC formula", {
    dt <- qc_n_input()
    out <- qc_capture(MungeSumstats::compute_nsize(dt, compute_n = "ldsc"))
    res <- as.data.frame(out$value$sumstats_dt)
    expect_identical(names(res), c("SNP", "N_CAS", "N_CON", "Neff"))
    # By hand: totals 1000, 1000, 600; mean case share at the maximum total
    # is 0.15, so Neff = 666.7, 1333.3 and 2000, truncated to 666 and 1333.
    expect_identical(res$Neff, qc_neff(dt$N_CAS, dt$N_CON, "ldsc"))
    expect_identical(res$Neff[1:2], c(666L, 1333L))
    # pins the current output: in doubles the mean share is
    # 0.15000000000000002, so row 3 is 1999.9999999999998 and truncates to
    # 1999, not 2000.
    expect_identical(res$Neff[3], 1999L)
    # The input table is not changed.
    expect_identical(names(dt), c("SNP", "N_CAS", "N_CON"))
})

test_that("compute_nsize names each Neff when several methods are given", {
    dt <- qc_n_input()
    out <- qc_capture(MungeSumstats::compute_nsize(
        dt, compute_n = c("ldsc", "giant", "metal"), imputation_ind = TRUE))
    res <- as.data.frame(out$value$sumstats_dt)
    expect_identical(names(res), c("SNP", "N_CAS", "N_CON", "Neff_ldsc",
                                   "Neff_giant", "Neff_metal",
                                   "IMPUTATION_Neff"))
    for (m in c("ldsc", "giant", "metal")) {
        expect_identical(res[[paste0("Neff_", m)]],
                         qc_neff(dt$N_CAS, dt$N_CON, m))
    }
    # By hand for row 1: 2 / (1/100 + 1/900) = 180.
    expect_identical(res$Neff_giant[1], 180L)
    expect_identical(res$IMPUTATION_Neff, rep(TRUE, 3))
})

test_that("compute_nsize 'sum' writes N, and a second method keeps Neff", {
    dt <- qc_n_input()
    out <- qc_capture(MungeSumstats::compute_nsize(
        dt, compute_n = c("sum", "giant")))
    res <- as.data.frame(out$value$sumstats_dt)
    expect_identical(names(res), c("SNP", "N_CAS", "N_CON", "N", "Neff"))
    expect_identical(res$N, c(1000L, 1000L, 600L))
    expect_identical(res$Neff, qc_neff(dt$N_CAS, dt$N_CON, "giant"))
})

test_that("compute_nsize with a number sets N and flags it", {
    dt <- data.table::data.table(SNP = c("rs1", "rs2"))
    out <- qc_capture(MungeSumstats::compute_nsize(dt, compute_n = 5000,
                                                   imputation_ind = TRUE))
    expect_contains(out$messages, "Assigning N=5000 for all SNPs.\n")
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs1", "rs2"), N = c(5000, 5000),
                                IMPUTATION_n = c(TRUE, TRUE)))
})

test_that("compute_nsize keeps an existing N unless force_new", {
    dt <- data.table::data.table(SNP = c("rs1", "rs2"), N = c(10L, 20L))
    out <- qc_capture(MungeSumstats::compute_nsize(dt, compute_n = 5000L,
                                                   imputation_ind = TRUE))
    expect_contains(out$messages, "N already exists within sumstats_dt.\n")
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs1", "rs2"), N = c(10L, 20L)))

    out <- qc_capture(MungeSumstats::compute_nsize(
        dt, compute_n = 5000L, imputation_ind = TRUE, force_new = TRUE))
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     data.frame(SNP = c("rs1", "rs2"), N = c(5000L, 5000L),
                                IMPUTATION_n = c(TRUE, TRUE)))
})

test_that("compute_nsize with 0 returns the input unchanged", {
    dt <- qc_n_input()
    out <- qc_capture(MungeSumstats::compute_nsize(dt, compute_n = 0L,
                                                   imputation_ind = TRUE))
    expect_identical(out$messages, character())
    expect_identical(as.data.frame(out$value$sumstats_dt),
                     as.data.frame(qc_n_input()))
    # return_list = FALSE gives the table itself.
    res <- MungeSumstats::compute_nsize(dt, compute_n = 0L,
                                        return_list = FALSE)
    expect_true(data.table::is.data.table(res))
})

test_that("compute_nsize says so and adds nothing without N_CAS and N_CON", {
    dt <- data.table::data.table(SNP = c("rs1", "rs2"))
    out <- qc_capture(MungeSumstats::compute_nsize(dt, compute_n = "ldsc"))
    expect_identical(out$messages, paste0(
        "WARNING: Neff column could not be calculated as the columns ",
        "N_CAS & N_CON were not found in the datset\n"))
    expect_identical(names(out$value$sumstats_dt), "SNP")
})

test_that("compute_sample_size_neff keeps an existing Neff unless force_new", {
    dt <- qc_n_input(Neff = c(1L, 2L, 3L))
    out <- qc_capture(MungeSumstats:::compute_sample_size_neff(
        dt, method = "giant"))
    expect_identical(out$messages, "Neff already exists (keeping original).\n")
    expect_identical(dt$Neff, c(1L, 2L, 3L))
    out <- qc_capture(MungeSumstats:::compute_sample_size_neff(
        dt, method = "giant", force_new = TRUE))
    expect_identical(dt$Neff, qc_neff(dt$N_CAS, dt$N_CON, "giant"))
})

test_that("compute_sample_size_n refuses N <= 0", {
    dt <- data.table::data.table(SNP = "rs1")
    out <- qc_capture(MungeSumstats:::compute_sample_size_n(dt, method = 0))
    expect_identical(out$messages,
                     "Warning: When method is an integer, must be >0.\n")
    expect_identical(names(dt), "SNP")
})

test_that("compute_sample_size reports an unknown method type", {
    dt <- data.table::data.table(SNP = "rs1")
    out <- qc_capture(MungeSumstats:::compute_sample_size(dt, method = TRUE))
    expect_match(out$messages, "^Warning: method must be one of:")
    expect_identical(names(dt), "SNP")
})

#### Effect and frequency header combinations ####

test_that("get_eff_frq_allele_combns joins each effect and allele header", {
    map <- data.frame(Uncorrected = c("BETA", "EFFECT", "A1", "ALLELE1", "A2"),
                      Corrected = c("BETA", "BETA", "A1", "A1", "A2"))
    res <- MungeSumstats:::get_eff_frq_allele_combns(mapping_file = map)
    expect_identical(names(res), c("UNCORRECTED", "CORRECTED", "ALLELE"))
    # 2 effect x 3 allele headers, 5 joining characters, both orders,
    # plus 21 fixed names.
    expect_identical(nrow(res), 2L * 3L * 5L * 2L + 21L)
    expect_identical(res$UNCORRECTED[1:6],
                     c("BETAA1", "BETAALLELE1", "BETAA2",
                       "EFFECTA1", "EFFECTALLELE1", "EFFECTA2"))
    expect_identical(res$UNCORRECTED[7:9], c("A1BETA", "ALLELE1BETA", "A2BETA"))
    expect_identical(res$UNCORRECTED[13], "BETA_A1")
    expect_identical(res$CORRECTED[1:60], rep("BETA", 60))
    expect_identical(res$ALLELE[1:6], c("A1", "A1", "A2", "A1", "A1", "A2"))
    expect_identical(res$UNCORRECTED[61:63], c("BETA1", "BETA2", "BETA0"))
    expect_identical(res$ALLELE[61:63], c("A1", "A2", "A*"))
    expect_identical(res$CORRECTED[81], "FRQ")
})
