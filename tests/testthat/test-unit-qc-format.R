# format_sumstats-level tests for the value checks and filters that need no
# reference genome. Every reference step is off (unit_format), but
# validate_parameters() still needs the GRCh37 packages, so each test skips
# without them. Each test pins the returned table (rows, row order, columns,
# column classes), the file written to save_path and, where a filter drops
# rows, its log under log_folder.

qc_capture <- function(expr) {
    msgs <- character()
    value <- withCallingHandlers(expr, message = function(m) {
        msgs <<- c(msgs, conditionMessage(m))
        invokeRestart("muffleMessage")
    })
    list(value = value, messages = msgs)
}

# Run format_sumstats with the settings of unit_format, keeping its
# messages, with logs and the output file under `dir`. An argument passed
# as NULL (rmv_chr = NULL) reaches format_sumstats as NULL.
qc_fs <- function(input, dir, ...) {
    skip_without_ref37()
    save_path <- file.path(dir, "out.tsv.gz")
    log_dir <- file.path(dir, "logs")
    args <- list(path = input, ref_genome = "GRCh37", on_ref_genome = FALSE,
                 infer_eff_direction = FALSE, strand_ambig_filter = FALSE,
                 bi_allelic_filter = FALSE, allele_flip_check = FALSE,
                 sort_coordinates = TRUE, return_data = TRUE, nThread = 1L,
                 save_path = save_path, log_folder = log_dir)
    extra <- list(...)
    args[names(extra)] <- extra
    out <- qc_capture(suppressWarnings(
        do.call(MungeSumstats::format_sumstats, args)))
    res <- out$value
    if (is.list(res) && !data.table::is.data.table(res)) {
        logs <- res$log_files
        res <- res$sumstats
    } else {
        logs <- NULL
    }
    list(data = res, messages = out$messages, save_path = save_path,
         log_dir = log_dir, log_files = logs)
}

qc_plain <- function(dt) {
    df <- as.data.frame(dt)
    df[] <- lapply(df, function(x) {
        attributes(x) <- NULL
        x
    })
    df
}

qc_read_text <- function(path) {
    as.data.frame(data.table::fread(path, colClasses = "character"))
}

qc_as_text <- function(df) {
    df <- as.data.frame(df)
    df[] <- lapply(df, as.character)
    rownames(df) <- NULL
    df
}

qc_log_names <- function(dir) {
    sort(list.files(dir))
}

# Twelve rows. Each named row trips one filter:
# rs2 INFO 0.5, rs3 FRQ 0.01, rs4 SE 0, rs5 BETA 0, rs6 N 100000,
# rs7 on X, rs8 A/T, rs9 an indel, row 10 repeats rs1 exactly.
qc_fs_input <- function() {
    data.table::data.table(
        SNP = c(paste0("rs", 1:9), "rs1", "rs11", "rs12"),
        CHR = c("1", "1", "1", "1", "1", "1", "X", "1", "1", "1", "2", "10"),
        BP = c(100L, 200L, 300L, 400L, 500L, 600L, 700L, 800L, 900L, 100L,
               150L, 50L),
        A1 = c("A", "A", "A", "A", "A", "A", "A", "A", "AG", "A", "C", "G"),
        A2 = c("G", "G", "G", "G", "G", "G", "G", "T", "G", "G", "T", "A"),
        BETA = c(0.1, 0.2, 0.3, 0.4, 0, 0.6, 0.7, 0.8, 0.9, 0.1, 0.11, 0.12),
        SE = c(0.01, 0.01, 0.01, 0, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01,
               0.01, 0.01),
        P = c(0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.01,
              0.11, 0.12),
        INFO = c(0.95, 0.5, rep(0.95, 10)),
        FRQ = c(0.3, 0.3, 0.01, rep(0.3, 9)),
        N = c(rep(1000L, 5), 100000L, rep(1000L, 6)))
}

qc_rows <- function(...) {
    # Input rows by position, in the order given.
    qc_fs_input()[c(...)]
}

test_that("format_sumstats with every filter off keeps all rows, sorted", {
    d <- unit_tempdir()
    res <- qc_fs(qc_fs_input(), d, INFO_filter = 0, FRQ_filter = 0,
                 pos_se = FALSE, effect_columns_nonzero = FALSE, N_std = 0,
                 rmv_chr = NULL, strand_ambig_filter = FALSE,
                 drop_indels = FALSE, check_dups = FALSE,
                 log_folder_ind = TRUE)
    # chr1 by BP (the two rs1 rows tie), then chr2, chr10, X.
    expected <- qc_rows(1, 10, 2, 3, 4, 5, 6, 8, 9, 11, 12, 7)
    expect_identical(qc_plain(res$data), qc_plain(expected))
    expect_identical(vapply(res$data, function(x) class(x)[1], ""),
                     c(SNP = "character", CHR = "character",
                       BP = "integer", A1 = "character", A2 = "character",
                       BETA = "numeric", SE = "numeric", P = "numeric",
                       INFO = "numeric", FRQ = "numeric", N = "integer"))
    expect_identical(qc_log_names(res$log_dir), character())
    expect_identical(qc_read_text(res$save_path), qc_as_text(expected))
    expect_identical(readLines(res$save_path)[1],
                     "SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP\tINFO\tFRQ\tN")
})

test_that("format_sumstats with every filter on drops one row per filter", {
    d <- unit_tempdir()
    res <- qc_fs(qc_fs_input(), d, INFO_filter = 0.9, FRQ_filter = 0.05,
                 pos_se = TRUE, effect_columns_nonzero = TRUE, N_std = 1,
                 rmv_chr = c("X", "Y", "MT"), strand_ambig_filter = TRUE,
                 drop_indels = TRUE, check_dups = TRUE,
                 log_folder_ind = TRUE)
    expected <- qc_rows(1, 11, 12)
    expect_identical(qc_plain(res$data), qc_plain(expected))
    expect_identical(qc_read_text(res$save_path), qc_as_text(expected))

    # The message for each filter carries its count.
    for (m in c(
        "Found 1 Indels. These will be removed",
        "1 sumstat rows are duplicated. These duplicates will be removed.",
        "1 SNPs are below the INFO threshold of 0.9 and will be removed.",
        "1 SNPs are below the FRQ threshold of 0.05 and will be removed.",
        "1 SNPs have SE values <= 0 and will be removed",
        "1 SNPs have effect values = 0 and will be removed",
        "1 SNPs have N values 1 standard deviations above the mean",
        "1 SNPs are on chromosomes X, Y, MT and will be removed.",
        paste0("1 SNPs are strand-ambiguous alleles including 1 A/T and 0 ",
               "C/G ambiguous SNPs."))) {
        expect_true(any(startsWith(res$messages, m)), info = m)
    }

    logs <- c("chr_excl", "dup_row", "effect_col_zero", "frq_filter",
              "indel", "info_filter", "n_large", "n_null", "se_neg",
              "snp_strand_ambiguous")
    expect_identical(qc_log_names(res$log_dir), paste0(logs, ".tsv.gz"))
    expect_identical(sort(names(res$log_files)), logs)
    # pins the current output: with N_dropNA = TRUE (the default) an n_null
    # log is written even when no N is NA; it holds the header only.
    expect_identical(readLines(file.path(res$log_dir, "n_null.tsv.gz")),
                     "SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP\tINFO\tFRQ\tN")
    log_rows <- list(indel = 9, dup_row = 10, info_filter = 2,
                     frq_filter = 3, se_neg = 4, effect_col_zero = 5,
                     n_large = 6, chr_excl = 7, snp_strand_ambiguous = 8)
    for (nm in names(log_rows)) {
        expect_identical(
            qc_read_text(file.path(res$log_dir, paste0(nm, ".tsv.gz"))),
            qc_as_text(qc_rows(log_rows[[nm]])), info = nm)
    }
})

test_that("format_sumstats filter defaults drop INFO, SE, X and duplicates", {
    d <- unit_tempdir()
    res <- qc_fs(qc_fs_input(), d, log_folder_ind = TRUE)
    # Defaults: INFO_filter 0.9, FRQ_filter 0, pos_se TRUE,
    # effect_columns_nonzero FALSE, N_std 5, rmv_chr X/Y/MT,
    # strand_ambig_filter FALSE (unit_format), drop_indels FALSE,
    # check_dups TRUE.
    expected <- qc_rows(1, 3, 5, 6, 8, 9, 11, 12)
    expect_identical(qc_plain(res$data), qc_plain(expected))
    expect_identical(qc_read_text(res$save_path), qc_as_text(expected))
    expect_identical(qc_log_names(res$log_dir),
                     c("chr_excl.tsv.gz", "dup_row.tsv.gz",
                       "info_filter.tsv.gz", "n_null.tsv.gz",
                       "se_neg.tsv.gz"))
    expect_identical(
        qc_read_text(file.path(res$log_dir, "se_neg.tsv.gz")),
        qc_as_text(qc_rows(4)))
})

test_that("format_sumstats N_std = 5 keeps an N 4 sd above the mean", {
    d <- unit_tempdir()
    n <- qc_fs_input()$N
    # The cut-off is computed on the rows left at that step: every row but
    # the duplicate (X goes only after the N check).
    keep <- n[-10]
    expect_true(max(keep) < mean(keep) + 5 * stats::sd(keep))
    expect_true(max(keep) > mean(keep) + 1 * stats::sd(keep))
    res <- qc_fs(qc_fs_input(), d, INFO_filter = 0, pos_se = FALSE,
                 N_std = 5)
    expect_true("rs6" %in% res$data$SNP)
    res1 <- qc_fs(qc_fs_input(), file.path(d, "b"), INFO_filter = 0,
                  pos_se = FALSE, N_std = 1)
    expect_false("rs6" %in% res1$data$SNP)
})

#### P-values ####

qc_p_input <- function(p) {
    unit_sumstats(P = p)
}

test_that("format_sumstats convert_small_p sets P = 5e-324 to 0", {
    d <- unit_tempdir()
    res <- qc_fs(qc_p_input(c(5e-324, 0.02, 0.03)), d,
                 convert_small_p = TRUE, imputation_ind = TRUE)
    expected <- unit_sumstats(P = c(0, 0.02, 0.03))
    expected[, convert_small_p_0 := c(TRUE, NA, NA)]
    expect_identical(qc_plain(res$data), qc_plain(expected))
    expect_true(any(startsWith(res$messages,
                               "1 p-values are <=5e-324 which")))
    expect_identical(readLines(res$save_path)[1:2], c(
        "SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP\tconvert_small_p_0",
        "rs1\t1\t100\tA\tG\t0.1\t0.01\t0\tTRUE"))

    res <- qc_fs(qc_p_input(c(5e-324, 0.02, 0.03)), file.path(d, "b"),
                 convert_small_p = FALSE, imputation_ind = TRUE)
    expect_identical(qc_plain(res$data),
                     qc_plain(unit_sumstats(P = c(5e-324, 0.02, 0.03))))
})

test_that("format_sumstats convert_large_p and convert_neg_p", {
    d <- unit_tempdir()
    res <- qc_fs(qc_p_input(c(1.5, -0.1, 0.03)), d, imputation_ind = TRUE)
    expected <- unit_sumstats(P = c(1, 0, 0.03))
    expected[, convert_large_p_1 := c(TRUE, NA, NA)]
    expected[, convert_neg_p_0 := c(NA, TRUE, NA)]
    expect_identical(qc_plain(res$data), qc_plain(expected))
    expect_true(any(startsWith(res$messages, "1 p-values are >1 which")))
    expect_true(any(startsWith(res$messages, "1 p-values are <0 which")))
    expect_identical(qc_read_text(res$save_path), qc_as_text(expected))

    res <- qc_fs(qc_p_input(c(1.5, -0.1, 0.03)), file.path(d, "b"),
                 convert_large_p = FALSE, convert_neg_p = FALSE,
                 imputation_ind = TRUE)
    expect_identical(qc_plain(res$data),
                     qc_plain(unit_sumstats(P = c(1.5, -0.1, 0.03))))
})

#### Z and N ####

test_that("format_sumstats compute_z = 'BETA' and 'P' add Z by formula", {
    d <- unit_tempdir()
    base <- unit_sumstats()
    res <- qc_fs(unit_sumstats(), d, compute_z = "BETA",
                 imputation_ind = TRUE)
    expect_identical(names(res$data),
                     c(names(base), "Z", "IMPUTATION_z_score_beta_se"))
    expect_equal(res$data$Z, base$BETA / base$SE, tolerance = 1e-12)
    expect_identical(res$data$IMPUTATION_z_score_beta_se, rep(TRUE, 3))
    written <- data.table::fread(res$save_path)
    expect_equal(written$Z, base$BETA / base$SE, tolerance = 1e-12)

    res <- qc_fs(unit_sumstats(), file.path(d, "b"), compute_z = "P")
    expect_identical(names(res$data), c(names(base), "Z"))
    expect_equal(res$data$Z,
                 stats::qnorm(base$P / 2, lower.tail = FALSE) *
                     sign(base$BETA),
                 tolerance = 1e-10)

    # Default compute_z = FALSE adds no Z.
    res <- qc_fs(unit_sumstats(), file.path(d, "c"))
    expect_identical(names(res$data), names(base))
})

test_that("format_sumstats keeps an input Z unless force_new_z", {
    d <- unit_tempdir()
    input <- unit_sumstats(Z = c(9, 9, 9))
    res <- qc_fs(input, d, compute_z = "BETA")
    expect_identical(res$data$Z, c(9, 9, 9))
    res <- qc_fs(input, file.path(d, "b"), compute_z = "BETA",
                 force_new_z = TRUE)
    expect_equal(res$data$Z, c(0.1 / 0.01, -0.2 / 0.02, 0.3 / 0.03),
                 tolerance = 1e-12)
})

test_that("format_sumstats compute_n = 5000 adds N to every row", {
    d <- unit_tempdir()
    res <- qc_fs(unit_sumstats(), d, compute_n = 5000L,
                 imputation_ind = TRUE)
    expected <- unit_sumstats(N = rep(5000L, 3), IMPUTATION_n = TRUE)
    expect_identical(qc_plain(res$data), qc_plain(expected))
    expect_identical(qc_read_text(res$save_path), qc_as_text(expected))
    # An input N is kept.
    res <- qc_fs(unit_sumstats(N = c(10L, 11L, 12L)), file.path(d, "b"),
                 compute_n = 5000L)
    expect_identical(res$data$N, c(10L, 11L, 12L))
})

test_that("format_sumstats compute_n methods give Neff by formula", {
    d <- unit_tempdir()
    cas <- c(100L, 200L, 300L)
    con <- c(900L, 800L, 300L)
    input <- unit_sumstats(N_CAS = cas, N_CON = con)
    res <- qc_fs(input, d, compute_n = c("ldsc", "giant", "metal"),
                 imputation_ind = TRUE)
    expect_identical(names(res$data),
                     c(names(unit_sumstats()), "N_CAS", "N_CON", "Neff_ldsc",
                       "Neff_giant", "Neff_metal", "IMPUTATION_Neff"))
    n <- cas + con
    p <- cas / n
    expect_identical(res$data$Neff_ldsc,
                     as.integer(n * p / mean(p[n == max(n)])))
    expect_identical(res$data$Neff_giant, as.integer(2 / (1 / cas + 1 / con)))
    expect_identical(res$data$Neff_metal, as.integer(4 / (1 / cas + 1 / con)))

    res <- qc_fs(input, file.path(d, "b"), compute_n = "sum")
    expect_identical(res$data$N, as.integer(cas + con))
})

test_that("format_sumstats rejects 'neff' and several numbers for compute_n", {
    skip_without_ref37()
    d <- unit_tempdir()
    expect_error(unit_format(unit_sumstats(), compute_n = "neff",
                             save_path = file.path(d, "a.tsv.gz")),
                 "Valid methods to compute N are")
    expect_error(unit_format(unit_sumstats(), compute_n = c(1, 2),
                             save_path = file.path(d, "b.tsv.gz")),
                 "Multiple integer values for compute_n")
})

test_that("format_sumstats convert_n_int rounds N and flags it", {
    d <- unit_tempdir()
    input <- unit_sumstats(N = c(1000.4, 1000.6, 1000))
    res <- qc_fs(input, d, imputation_ind = TRUE)
    expected <- unit_sumstats(N = c(1000, 1001, 1000),
                              convert_n_integer = c(TRUE, TRUE, NA))
    expect_identical(qc_plain(res$data), qc_plain(expected))
    expect_identical(qc_read_text(res$save_path), qc_as_text(expected))

    res <- qc_fs(input, file.path(d, "b"), convert_n_int = FALSE,
                 imputation_ind = TRUE)
    expect_identical(qc_plain(res$data), qc_plain(input))
})

test_that("format_sumstats impute_beta takes BETA = log(OR)", {
    d <- unit_tempdir()
    or <- c(1.2, 0.8, 1.5)
    input <- unit_sumstats(BETA = NULL, OR = or)
    res <- qc_fs(input, d, impute_beta = TRUE, imputation_ind = TRUE)
    expect_identical(names(res$data),
                     c("SNP", "CHR", "BP", "A1", "A2", "SE", "P", "OR",
                       "BETA", "IMPUTATION_BETA"))
    expect_equal(res$data$BETA, log(or), tolerance = 1e-12)
    expect_identical(res$data$IMPUTATION_BETA, rep(TRUE, 3))

    res <- qc_fs(input, file.path(d, "b"), impute_beta = FALSE)
    expect_identical(names(res$data),
                     c("SNP", "CHR", "BP", "A1", "A2", "SE", "P", "OR"))
    expect_true(any(startsWith(res$messages,
                               "BETA is not present but can be imputed")))
})

test_that("format_sumstats impute_se takes SE = |BETA / qnorm(P/2)|", {
    d <- unit_tempdir()
    input <- unit_sumstats(SE = NULL)
    res <- qc_fs(input, d, impute_se = TRUE, imputation_ind = TRUE)
    expect_identical(names(res$data),
                     c("SNP", "CHR", "BP", "A1", "A2", "BETA", "P", "SE",
                       "IMPUTATION_SE"))
    expect_equal(res$data$SE, abs(input$BETA / stats::qnorm(input$P / 2)),
                 tolerance = 1e-12)

    res <- qc_fs(input, file.path(d, "b"), impute_se = FALSE)
    expect_identical(names(res$data),
                     c("SNP", "CHR", "BP", "A1", "A2", "BETA", "P"))
})

#### N_dropNA ####

test_that("format_sumstats N_dropNA decides NA N once drop_na_cols lets it by", {
    d <- unit_tempdir()
    input <- unit_sumstats(N = c(1000L, NA, 1000L))
    cols <- c("SNP", "CHR", "BP", "A1", "A2", "BETA", "SE", "P")
    res <- qc_fs(input, d, drop_na_cols = cols, N_dropNA = TRUE,
                 log_folder_ind = TRUE)
    expect_identical(res$data$SNP, c("rs1", "rs3"))
    expect_true(any(startsWith(
        res$messages, "1 SNPs have N values that are NA and will be removed")))
    expect_identical(qc_log_names(res$log_dir), "n_null.tsv.gz")

    res <- qc_fs(input, file.path(d, "b"), drop_na_cols = cols,
                 N_dropNA = FALSE, log_folder_ind = TRUE)
    expect_identical(qc_plain(res$data), qc_plain(input))
    expect_identical(qc_log_names(res$log_dir), character())

    # With the default drop_na_cols the NA N row goes earlier, as missing data.
    res <- qc_fs(input, file.path(d, "c"), N_dropNA = FALSE,
                 log_folder_ind = TRUE)
    expect_identical(res$data$SNP, c("rs1", "rs3"))
    expect_identical(qc_log_names(res$log_dir), "missing_data.tsv.gz")
})

#### FRQ as MAF ####

test_that("format_sumstats frq_is_maf = FALSE renames FRQ", {
    d <- unit_tempdir()
    input <- unit_sumstats(FRQ = c(0.6, 0.7, 0.2))
    res <- qc_fs(input, d)
    expect_identical(names(res$data), names(input))
    res <- qc_fs(input, file.path(d, "b"), frq_is_maf = FALSE)
    expect_identical(names(res$data),
                     c(names(unit_sumstats()), "MAJOR_ALLELE_FRQ"))
    expect_identical(res$data$MAJOR_ALLELE_FRQ, c(0.6, 0.7, 0.2))
    expect_identical(readLines(res$save_path)[1],
                     "SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP\tMAJOR_ALLELE_FRQ")
})

#### CHR ####

qc_chr_input <- function() {
    unit_sumstats(SNP = paste0("rs", 1:4), CHR = c("chr1", "X", "MT", "2"),
                  BP = c(100L, 200L, 300L, 400L), A1 = "A", A2 = "G",
                  BETA = 0.1, SE = 0.01, P = 0.01)
}

test_that("format_sumstats chr_style writes each style's names", {
    d <- unit_tempdir()
    styles <- list(Ensembl = c("1", "2", "X", "MT"),
                   NCBI = c("1", "2", "X", "MT"),
                   UCSC = c("chr1", "chr2", "chrX", "chrM"),
                   dbSNP = c("ch1", "ch2", "chX", "chMT"))
    for (s in names(styles)) {
        res <- qc_fs(qc_chr_input(), file.path(d, s), chr_style = s,
                     rmv_chr = NULL)
        expect_identical(res$data$SNP, c("rs1", "rs4", "rs2", "rs3"),
                         info = s)
        expect_identical(qc_plain(res$data)$CHR, styles[[s]], info = s)
        expect_identical(qc_read_text(res$save_path)$CHR, styles[[s]],
                         info = s)
    }
    expect_error(unit_format(qc_chr_input(), chr_style = "Gencode",
                             save_path = file.path(d, "x.tsv.gz")),
                 "chr_style must be one of")
})

test_that("format_sumstats rmv_chr default, other sets and an invalid name", {
    d <- unit_tempdir()
    res <- qc_fs(qc_chr_input(), d, log_folder_ind = TRUE)
    expect_identical(res$data$SNP, c("rs1", "rs4"))
    expect_true(any(startsWith(
        res$messages, "2 SNPs are on chromosomes X, Y, MT and will be removed")))
    expect_identical(qc_log_names(res$log_dir), "chr_excl.tsv.gz")
    expect_identical(
        qc_read_text(file.path(res$log_dir, "chr_excl.tsv.gz"))[, 1:3],
        data.frame(SNP = c("rs2", "rs3"), CHR = c("X", "MT"),
                   BP = c("200", "300")))

    res <- qc_fs(qc_chr_input(), file.path(d, "b"), rmv_chr = "2")
    expect_identical(res$data$SNP, c("rs1", "rs2", "rs3"))
    expect_identical(res$data$CHR, c("1", "X", "MT"))

    expect_error(unit_format(qc_chr_input(), rmv_chr = "chrX",
                             save_path = file.path(d, "x.tsv.gz")),
                 "rmv_chr choices must be one or more of")
})

#### Sorting ####

qc_sort_input <- function() {
    unit_sumstats(SNP = paste0("rs", 1:7),
                  CHR = c("10", "2", "X", "1", "2", "1", "10"),
                  BP = c(5L, 3L, 1L, 7L, 3L, 7L, 2L),
                  A1 = "A", A2 = "G", BETA = 0.1, SE = 0.01,
                  P = c(0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07))
}

test_that("format_sumstats sort_coordinates orders 1, 2, 10, X with ties", {
    d <- unit_tempdir()
    res <- qc_fs(qc_sort_input(), d, rmv_chr = NULL)
    # By hand: chr1 BP 7 (rs4, rs6), chr2 BP 3 (rs2, rs5), chr10 BP 2 then 5,
    # then X. Ties keep SNP order, which is also input order here.
    expected <- qc_sort_input()[c(4, 6, 2, 5, 7, 1, 3)]
    expect_identical(qc_plain(res$data), qc_plain(expected))
    expect_identical(qc_read_text(res$save_path), qc_as_text(expected))
})

test_that("format_sumstats sort_coordinates = FALSE leaves rows in SNP order", {
    d <- unit_tempdir()
    input <- qc_sort_input()[c(7, 3, 1, 5, 2, 6, 4)]
    res <- qc_fs(input, d, rmv_chr = NULL, sort_coordinates = FALSE)
    # The duplicate-row check keys the table on SNP, CHR, BP, A1, A2, so
    # with no coordinate sort the rows come out in SNP order.
    expected <- qc_sort_input()
    expect_identical(qc_plain(res$data), qc_plain(expected))
})

#### Duplicates, indels and strand ####

test_that("format_sumstats check_dups drops an exact duplicate row", {
    d <- unit_tempdir()
    input <- unit_sumstats()[c(1, 2, 3, 2)]
    res <- qc_fs(input, d, log_folder_ind = TRUE)
    expect_identical(qc_plain(res$data), qc_plain(unit_sumstats()))
    expect_identical(qc_log_names(res$log_dir), "dup_row.tsv.gz")
    expect_identical(qc_read_text(file.path(res$log_dir, "dup_row.tsv.gz")),
                     qc_as_text(unit_sumstats()[2]))

    res <- qc_fs(input, file.path(d, "b"), check_dups = FALSE)
    expect_identical(qc_plain(res$data),
                     qc_plain(unit_sumstats()[c(1, 2, 2, 3)]))
})

test_that("format_sumstats drop_indels removes indels; indels alone does not", {
    d <- unit_tempdir()
    input <- unit_sumstats(A1 = c("A", "CT", "G"))
    res <- qc_fs(input, d, drop_indels = TRUE, log_folder_ind = TRUE)
    expect_identical(qc_plain(res$data), qc_plain(input[c(1, 3)]))
    expect_identical(qc_log_names(res$log_dir), "indel.tsv.gz")
    expect_identical(qc_read_text(file.path(res$log_dir, "indel.tsv.gz")),
                     qc_as_text(input[2]))
    # Without the bi-allelic filter, indels = TRUE or FALSE changes nothing.
    for (ind in c(TRUE, FALSE)) {
        res <- qc_fs(input, file.path(d, paste0("i", ind)), indels = ind)
        expect_identical(qc_plain(res$data), qc_plain(input), info = ind)
    }
})

test_that("format_sumstats strand_ambig_filter drops A/T and C/G rows", {
    d <- unit_tempdir()
    input <- unit_sumstats(A1 = c("A", "C", "G"), A2 = c("T", "G", "A"))
    res <- qc_fs(input, d, strand_ambig_filter = TRUE, log_folder_ind = TRUE)
    expect_identical(qc_plain(res$data), qc_plain(input[3]))
    expect_identical(qc_log_names(res$log_dir),
                     "snp_strand_ambiguous.tsv.gz")
    expect_identical(
        qc_read_text(file.path(res$log_dir, "snp_strand_ambiguous.tsv.gz")),
        qc_as_text(input[1:2]))
    res <- qc_fs(input, file.path(d, "b"), strand_ambig_filter = FALSE)
    expect_identical(qc_plain(res$data), qc_plain(input))
})

test_that("format_sumstats imputation_ind = FALSE adds no flag columns", {
    d <- unit_tempdir()
    res <- qc_fs(unit_sumstats(P = c(1.5, -0.1, 5e-324), N = c(1.4, 2, 3)),
                 d, compute_z = "BETA", imputation_ind = FALSE)
    expect_identical(names(res$data),
                     c(names(unit_sumstats()), "N", "Z"))
    expect_identical(res$data$P, c(1, 0, 0))
    expect_identical(res$data$N, c(1, 2, 3))
})
