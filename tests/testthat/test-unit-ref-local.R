# Reference-step functions run on hand-made reference tables, so no SNPlocs
# package is loaded. Every expected value below is written out by hand.

# A data.table as a plain data.frame: no key, index or row names, so
# identical() compares only names, column classes and values.
ref_plain <- function(dt) {
    x <- as.data.frame(dt)
    attr(x, "sorted") <- NULL
    attr(x, "index") <- NULL
    rownames(x) <- NULL
    x
}

ref_expect_dt <- function(res, expected) {
    testthat::expect_identical(ref_plain(res), ref_plain(expected))
}

# check_save_path() output for a fresh log folder, written as .tsv.gz.
ref_save_out <- function(env = parent.frame()) {
    d <- unit_tempdir(env)
    suppressMessages(MungeSumstats:::check_save_path(
        save_path = file.path(d, "out.tsv.gz"),
        log_folder = file.path(d, "logs"),
        log_folder_ind = TRUE, tabix_index = FALSE, write_vcf = FALSE
    ))
}

# Default arguments overridden by name. Unlike utils::modifyList() this
# neither merges data.tables column by column nor drops NULL values.
ref_args <- function(defaults, over) {
    defaults[names(over)] <- over
    defaults
}

ref_keyed <- function(...) {
    rs <- data.table::data.table(...)
    data.table::setkey(rs, SNP)
    rs
}

#### check_allele_flip ####

# Eight SNPs in rs order. Reference alleles: rs101 G, rs102 C, rs103 T,
# rs104 A, rs105 G, rs107 T, rs108 C; rs106 is not on the reference.
# rs102, rs104 and rs107 carry the reference base as A2 (flip);
# rs105 matches on neither allele (drop); the rest carry it as A1.
ref_flip_sorted <- data.table::data.table(
    SNP = paste0("rs10", 1:8),
    CHR = "1",
    BP = 1001:1008,
    A1 = c("G", "T", "T", "G", "A", "C", "C", "C"),
    A2 = c("A", "C", "C", "A", "C", "T", "T", "A"),
    BETA = c(0.11, 0.12, -0.13, 0.14, 0.15, -0.16, 0.17, 0.18),
    Z = c(2.1, 2.2, -2.3, 2.4, 2.5, -2.6, 2.7, 2.8),
    FRQ = c(0.11, 0.22, 0.33, 0.44, 0.55, 0.66, 0.77, 0.88),
    SE = 0.05,
    P = c(0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08)
)
# the input is shuffled so the keyed (SNP) order of the result shows
ref_flip_in <- ref_flip_sorted[c(4, 1, 7, 2, 5, 8, 3, 6)]
ref_flip_rs <- ref_keyed(
    SNP = paste0("rs10", c(1:5, 7:8)),
    ref_allele = c("G", "C", "T", "A", "G", "T", "C")
)
ref_flip_rows <- c(2L, 4L, 7L)

ref_run_flip <- function(...) {
    args <- ref_args(list(
        sumstats_dt = data.table::copy(ref_flip_in), path = "",
        ref_genome = "GRCh37", rsids = data.table::copy(ref_flip_rs),
        allele_flip_check = TRUE, allele_flip_drop = TRUE,
        allele_flip_z = TRUE, allele_flip_frq = TRUE,
        bi_allelic_filter = TRUE, flip_frq_as_biallelic = FALSE,
        imputation_ind = FALSE, log_folder_ind = FALSE,
        check_save_out = NULL, tabix_index = FALSE, nThread = 1,
        log_files = list(), mapping_file = MungeSumstats:::sumstatsColHeaders,
        dbSNP = 155, dbSNP_tarball = NULL
    ), list(...))
    do.call(MungeSumstats:::check_allele_flip, args)
}

# expected result written row by row from ref_flip_sorted
ref_flip_expected <- function(flip_z = TRUE, flip_frq = TRUE, drop = TRUE) {
    e <- data.table::copy(ref_flip_sorted)
    i <- ref_flip_rows
    a1 <- e$A1[i]
    e$A1[i] <- e$A2[i]
    e$A2[i] <- a1
    e$BETA[i] <- -e$BETA[i]
    if (flip_z) e$Z[i] <- -e$Z[i]
    if (flip_frq) e$FRQ[i] <- 1 - e$FRQ[i]
    if (drop) e <- e[-5]
    e
}

test_that("check_allele_flip flips exactly the rows whose A2 is the reference", {
    msgs <- testthat::capture_messages(res <- ref_run_flip())
    expect_true(any(grepl(paste(
        "There are 1 SNPs where neither A1 nor A2 match the reference",
        "genome. These will be removed."), msgs, fixed = TRUE)))
    expect_true(any(grepl(
        "There are 3 SNPs where A1 doesn't match the reference genome.",
        msgs, fixed = TRUE)))
    ref_expect_dt(res$sumstats_dt, ref_flip_expected())
    # rows come back in SNP order, keyed on SNP
    expect_identical(data.table::key(res$sumstats_dt), "SNP")
    # the returned reference is cut to the SNPs of the input
    expect_identical(res$rsids$SNP, ref_flip_rs$SNP)
    expect_identical(res$log_files, list())
})

test_that("check_allele_flip: allele_flip_z and allele_flip_frq FALSE leave Z and FRQ", {
    res <- suppressMessages(ref_run_flip(allele_flip_z = FALSE))
    ref_expect_dt(res$sumstats_dt, ref_flip_expected(flip_z = FALSE))
    res <- suppressMessages(ref_run_flip(allele_flip_frq = FALSE))
    ref_expect_dt(res$sumstats_dt, ref_flip_expected(flip_frq = FALSE))
    # with FRQ left alone, a non-bi-allelic run need not stop
    res <- suppressMessages(ref_run_flip(allele_flip_frq = FALSE,
                                         bi_allelic_filter = FALSE))
    ref_expect_dt(res$sumstats_dt, ref_flip_expected(flip_frq = FALSE))
})

test_that("check_allele_flip: allele_flip_drop = FALSE keeps the mismatched row as it was", {
    msgs <- testthat::capture_messages(
        res <- ref_run_flip(allele_flip_drop = FALSE))
    expect_false(any(grepl("neither A1 nor A2", msgs)))
    ref_expect_dt(res$sumstats_dt, ref_flip_expected(drop = FALSE))
})

test_that("check_allele_flip: FRQ guard and flip_frq_as_biallelic", {
    expect_error(
        suppressMessages(ref_run_flip(bi_allelic_filter = FALSE)),
        "only bi-allelic SNPs can be considered"
    )
    msgs <- testthat::capture_messages(res <- ref_run_flip(
        bi_allelic_filter = FALSE, flip_frq_as_biallelic = TRUE))
    expect_true(any(grepl(paste0(
        "Note: You have set flip_frq_as_biallelic to TRUE meaning of the 3 ",
        "SNPs to be flipped"), msgs, fixed = TRUE)))
    ref_expect_dt(res$sumstats_dt, ref_flip_expected())
})

test_that("check_allele_flip: imputation_ind adds a flipped column on flipped rows only", {
    res <- suppressMessages(ref_run_flip(imputation_ind = TRUE))
    e <- ref_flip_expected()
    e[, flipped := c(NA, TRUE, NA, TRUE, NA, TRUE, NA)]
    ref_expect_dt(res$sumstats_dt, e)
})

test_that("check_allele_flip: allele_flip_check = FALSE or no A2 returns the input untouched", {
    res <- ref_run_flip(allele_flip_check = FALSE)
    ref_expect_dt(res$sumstats_dt, ref_flip_in)
    no_a2 <- ref_flip_in[, !"A2"]
    res <- ref_run_flip(sumstats_dt = data.table::copy(no_a2))
    ref_expect_dt(res$sumstats_dt, no_a2)
})

test_that("check_allele_flip writes the dropped row to alleles_dont_match_ref_gen", {
    cso <- ref_save_out()
    res <- suppressMessages(ref_run_flip(log_folder_ind = TRUE,
                                         check_save_out = cso))
    path <- file.path(cso$log_folder, "alleles_dont_match_ref_gen.tsv.gz")
    expect_identical(res$log_files,
                     list(alleles_dont_match_ref_gen = path))
    expect_identical(sort(list.files(cso$log_folder)),
                     "alleles_dont_match_ref_gen.tsv.gz")
    lines <- readLines(path)
    expect_identical(lines, c(
        paste("SNP", "CHR", "BP", "A1", "A2", "BETA", "Z", "FRQ", "SE", "P",
              "ref_gen_allele", "match_type", sep = "\t"),
        paste("rs105", "1", "1005", "A", "C", "0.15", "2.5", "0.55", "0.05",
              "0.05", "G", "NA", sep = "\t")
    ))
    # a second log of the same name in one run gets a _2 suffix
    res2 <- suppressMessages(ref_run_flip(
        log_folder_ind = TRUE, check_save_out = cso,
        log_files = res$log_files))
    expect_identical(names(res2$log_files),
                     c("alleles_dont_match_ref_gen",
                       "alleles_dont_match_ref_gen_2"))
    expect_true(file.exists(file.path(
        cso$log_folder, "alleles_dont_match_ref_gen_2.tsv.gz")))
})

#### check_bi_allelic ####

# IUPAC codes of two bases or fewer are bi-allelic: R (A/G), Y (C/T),
# K (G/T). V (A/C/G) and N (A/C/G/T) are not. rs205 is not on the reference.
ref_bi_sorted <- data.table::data.table(
    SNP = paste0("rs20", 1:6), CHR = "2", BP = 2001:2006,
    A1 = c("A", "C", "C", "A", "G", "G"),
    A2 = c("G", "A", "T", "C", "A", "T"),
    BETA = c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6), P = 0.5
)
ref_bi_in <- ref_bi_sorted[c(6, 2, 4, 1, 5, 3)]
ref_bi_rs <- ref_keyed(
    SNP = paste0("rs20", c(1:4, 6)),
    alleles_as_ambig = c("R", "V", "Y", "N", "K")
)

ref_run_bi <- function(...) {
    args <- ref_args(list(
        sumstats_dt = data.table::copy(ref_bi_in), path = "",
        ref_genome = "GRCh37", bi_allelic_filter = TRUE,
        rsids = data.table::copy(ref_bi_rs), log_folder_ind = FALSE,
        check_save_out = NULL, tabix_index = FALSE, nThread = 1,
        log_files = list(), dbSNP = 155, dbSNP_tarball = NULL
    ), list(...))
    do.call(MungeSumstats:::check_bi_allelic, args)
}

test_that("check_bi_allelic drops the V and N SNPs and keeps the off-reference one", {
    cso <- ref_save_out()
    expect_message(
        res <- ref_run_bi(log_folder_ind = TRUE, check_save_out = cso),
        "2 SNPs are non-biallelic. These will be removed.", fixed = TRUE
    )
    ref_expect_dt(res$sumstats_dt, ref_bi_sorted[c(1, 3, 5, 6)])
    path <- file.path(cso$log_folder, "snp_bi_allelic.tsv.gz")
    expect_identical(res$log_files, list(snp_bi_allelic = path))
    logged <- data.table::fread(path, colClasses = list(character = "CHR"))
    ref_expect_dt(logged, ref_bi_sorted[c(2, 4)])
})

test_that("check_bi_allelic: bi_allelic_filter = FALSE, or all bi-allelic, changes nothing", {
    res <- ref_run_bi(bi_allelic_filter = FALSE)
    ref_expect_dt(res$sumstats_dt, ref_bi_in)
    expect_identical(res$rsids, ref_bi_rs)
    rs <- data.table::copy(ref_bi_rs)[, alleles_as_ambig := "R"]
    res <- suppressMessages(ref_run_bi(rsids = rs))
    # no row is dropped, so the input order stays
    ref_expect_dt(res$sumstats_dt, ref_bi_in)
})

#### check_no_allele ####

# rs301 ref A alt G; rs302 ref C alts T,G; rs303 ref G alt A; rs304 absent
ref_allele_rs <- ref_keyed(
    SNP = c("rs301", "rs302", "rs303"),
    ref_allele = c("A", "C", "G"),
    alt_alleles = list("G", c("T", "G"), "A")
)

ref_run_no_allele <- function(ss, ...) {
    args <- ref_args(list(
        sumstats_dt = data.table::copy(ss), path = "",
        ref_genome = "GRCh37", rsids = data.table::copy(ref_allele_rs),
        imputation_ind = FALSE, allele_flip_check = FALSE,
        log_folder_ind = FALSE, check_save_out = NULL, tabix_index = FALSE,
        nThread = 1, log_files = list(), bi_allelic_filter = FALSE,
        dbSNP = 155, dbSNP_tarball = NULL
    ), list(...))
    do.call(MungeSumstats:::check_no_allele, args)
}

test_that("check_no_allele imputes both alleles and logs the SNP it cannot find", {
    ss <- data.table::data.table(
        SNP = c("rs303", "rs304", "rs301", "rs302"), BETA = c(0.3, 0.4, 0.1, 0.2),
        CHR = "1", BP = c(3L, 4L, 1L, 2L), P = 0.5
    )
    cso <- ref_save_out()
    msgs <- testthat::capture_messages(res <- ref_run_no_allele(
        ss, imputation_ind = TRUE, log_folder_ind = TRUE,
        check_save_out = cso))
    expect_true(any(grepl("bi_allelic_filter has been forced to TRUE", msgs)))
    expect_true(any(grepl("Deriving both A1 and A2 from reference genome",
                          msgs, fixed = TRUE)))
    expected <- data.table::data.table(
        SNP = c("rs301", "rs302", "rs303"), CHR = "1", BP = 1:3,
        A1 = c("A", "C", "G"), A2 = c("G", "T", "A"),
        BETA = c(0.1, 0.2, 0.3), P = 0.5,
        # pins the current output: the helper column alt_alleles is kept
        alt_alleles = c("G", "T,G", "A"),
        IMPUTATION_A1 = TRUE, IMPUTATION_A2 = TRUE
    )
    ref_expect_dt(res$sumstats_dt, expected)
    expect_true(res$bi_allelic_filter)
    expect_false(res$allele_flip_check)
    path <- file.path(cso$log_folder, "alleles_not_found_from_snp.tsv.gz")
    expect_identical(res$log_files, list(alleles_not_found_from_snp = path))
    # the log holds the input columns plus those added on the way; A1 is
    # NA and alt_alleles empty for the SNP not found. The column order pins
    # the current output.
    lines <- strsplit(readLines(path), "\t")
    expect_length(lines, 2)
    expect_identical(lines[[1]], c("SNP", "BETA", "CHR", "BP", "P", "A1",
                                   "alt_alleles", "A2", "IMPUTATION_A1",
                                   "IMPUTATION_A2"))
    expect_identical(lines[[2]][c(1:7, 9:10)],
                     c("rs304", "0.4", "1", "4", "0.5", "NA", "", "TRUE", "TRUE"))
})

test_that("check_no_allele derives A1 from the reference when only A2 is given", {
    ss <- data.table::data.table(
        SNP = c("rs302", "rs301", "rs303"), CHR = "1", BP = c(2L, 1L, 3L),
        A2 = c("T", "G", "A"), BETA = c(0.2, 0.1, 0.3), P = 0.5
    )
    expect_message(res <- ref_run_no_allele(ss, bi_allelic_filter = FALSE),
                   "Deriving A1 from reference genome")
    expected <- data.table::data.table(
        SNP = c("rs301", "rs302", "rs303"), CHR = "1", BP = 1:3,
        A1 = c("A", "C", "G"), A2 = c("G", "T", "A"),
        BETA = c(0.1, 0.2, 0.3), P = 0.5
    )
    ref_expect_dt(res$sumstats_dt, expected)
    # one allele given: flipping is switched on, bi_allelic_filter is not
    expect_true(res$allele_flip_check)
    expect_false(res$bi_allelic_filter)
})

test_that("check_no_allele derives A2 as the first alternative allele", {
    ss <- data.table::data.table(
        SNP = c("rs302", "rs301"), CHR = "1", BP = c(2L, 1L),
        A1 = c("C", "A"), BETA = c(0.2, 0.1), P = 0.5
    )
    res <- suppressMessages(ref_run_no_allele(ss, imputation_ind = TRUE))
    expected <- data.table::data.table(
        SNP = c("rs301", "rs302"), CHR = "1", BP = 1:2,
        A1 = c("A", "C"), A2 = c("G", "T"), BETA = c(0.1, 0.2), P = 0.5,
        # pins the current output: the helper column alt_alleles is kept
        alt_alleles = c("G", "T,G"), IMPUTATION_A2 = TRUE
    )
    ref_expect_dt(res$sumstats_dt, expected)
    expect_true(res$allele_flip_check)
    expect_true(res$bi_allelic_filter)
})

test_that("check_no_allele does nothing when both alleles are present", {
    ss <- unit_sumstats()
    res <- ref_run_no_allele(ss, rsids = NULL)
    ref_expect_dt(res$sumstats_dt, ss)
    expect_null(res$rsids)
})

#### check_on_ref_genome (no CHR/BP, reload mocked) ####

ref_on_rs <- ref_keyed(SNP = c("rs501", "rs502", "rs504"))
ref_on_in <- data.table::data.table(
    SNP = c("rs504", "rs501", "rs503", "rs502"),
    A1 = c("A", "C", "G", "A"), A2 = c("G", "T", "A", "C"),
    BETA = c(0.1, 0.2, 0.3, 0.5), P = 0.5
)

test_that("check_on_ref_genome without CHR/BP drops and logs off-reference SNPs", {
    testthat::local_mocked_bindings(
        load_ref_genome_data = function(...) data.table::copy(ref_on_rs),
        .package = "MungeSumstats"
    )
    cso <- ref_save_out()
    msgs <- testthat::capture_messages(
        res <- MungeSumstats:::check_on_ref_genome(
            sumstats_dt = data.table::copy(ref_on_in), path = "",
            ref_genome = "GRCh37", on_ref_genome = TRUE, indels = FALSE,
            rsids = data.table::copy(ref_on_rs), imputation_ind = FALSE,
            log_folder_ind = TRUE, check_save_out = cso, tabix_index = FALSE,
            nThread = 1, log_files = list(), dbSNP = 155,
            dbSNP_tarball = NULL))
    expect_true(any(grepl(
        "1 SNPs are not on the reference genome. These will be removed",
        msgs, fixed = TRUE)))
    ref_expect_dt(res$sumstats_dt, ref_on_in[c(2, 4, 1)])
    path <- file.path(cso$log_folder, "snp_not_on_ref_gen.tsv.gz")
    expect_identical(res$log_files, list(snp_not_on_ref_gen = path))
    expect_identical(readLines(path), c(
        "SNP\tA1\tA2\tBETA\tP", "rs503\tG\tA\t0.3\t0.5"))
})

test_that("check_on_ref_genome: on_ref_genome = FALSE returns the input", {
    res <- MungeSumstats:::check_on_ref_genome(
        sumstats_dt = data.table::copy(ref_on_in), path = "",
        ref_genome = "GRCh37", on_ref_genome = FALSE, indels = TRUE,
        rsids = NULL, imputation_ind = FALSE, log_folder_ind = FALSE,
        check_save_out = NULL, tabix_index = FALSE, nThread = 1,
        log_files = list(), dbSNP = 155, dbSNP_tarball = NULL)
    ref_expect_dt(res$sumstats_dt, ref_on_in)
    expect_null(res$rsids)
})

#### get_unique_name_log_file ####

test_that("get_unique_name_log_file appends the first free number", {
    f <- MungeSumstats:::get_unique_name_log_file
    expect_identical(f("snp_bi_allelic", list()), "snp_bi_allelic")
    expect_identical(f("a", list(a = 1)), "a_2")
    expect_identical(f("a", list(a = 1, a_2 = 1, a_3 = 1)), "a_4")
    expect_identical(f("a", list(a = 1, a_3 = 1)), "a_2")
})

#### get_eff_frq_allele_combns ####

test_that("get_eff_frq_allele_combns builds every effect/allele name pair", {
    res <- MungeSumstats:::get_eff_frq_allele_combns()
    m <- MungeSumstats:::sumstatsColHeaders
    n_eff <- sum(m$Corrected %in%
                     c("BETA", "OR", "LOG_ODDS", "SIGNED_SUMSTAT", "Z", "FRQ"))
    n_allele <- sum(m$Corrected %in% c("A1", "A2", "A*"))
    # five joining characters, each in both orders, plus 21 custom names
    expect_identical(nrow(res), 10L * n_eff * n_allele + 21L)
    expect_identical(names(res), c("UNCORRECTED", "CORRECTED", "ALLELE"))
    look <- function(u) unlist(res[UNCORRECTED == u][1, .(CORRECTED, ALLELE)],
                               use.names = FALSE)
    expect_identical(look("BETA_A1"), c("BETA", "A1"))
    expect_identical(look("A1_BETA"), c("BETA", "A1"))
    expect_identical(look("FRQ.A2"), c("FRQ", "A2"))
    expect_identical(look("A0FRQ"), c("FRQ", "A*"))
    expect_identical(look("Z EFFECT_ALLELE"), c("Z", "A2"))
    expect_identical(look("FREQ0.HAPMAP"), c("FRQ", "A*"))
    expect_identical(tail(res$UNCORRECTED, 1), "FREQ0.HAPMAP")
    # only the effect columns asked for are paired
    res_b <- MungeSumstats:::get_eff_frq_allele_combns(eff_frq_cols = "BETA")
    expect_identical(unique(res_b$CORRECTED), c("BETA", "FRQ"))
    expect_identical(sum(res_b$CORRECTED == "FRQ"), 18L)
})

#### infer_effect_column without the reference ####

ref_ambig <- function(eff_name = "FRQ_A1") {
    dt <- data.table::data.table(
        SNP = c("rs1", "rs2", "rs3"), CHR = "1", BP = 1:3,
        A1 = c("A", "C", "G"), A2 = c("G", "T", "C"),
        X = c(0.1, 0.2, 0.3), BETA = c(0.5, -0.5, 0.2), P = 0.01
    )
    data.table::setnames(dt, "X", eff_name)
    dt
}

test_that("infer_effect_column is a no-op with both switches off", {
    dt <- ref_ambig()
    expect_no_message(res <- MungeSumstats::infer_effect_column(
        data.table::copy(dt), infer_eff_direction = FALSE,
        eff_on_minor_alleles = FALSE))
    expect_identical(names(res), "sumstats_dt")
    ref_expect_dt(res$sumstats_dt, dt)
    res <- MungeSumstats::infer_effect_column(
        data.table::copy(dt), infer_eff_direction = FALSE, return_list = FALSE)
    ref_expect_dt(res, dt)
})

test_that("infer_effect_column swaps A1/A2 names when FRQ_A1 names the effect allele", {
    dt <- ref_ambig("FRQ_A1")
    expect_message(res <- MungeSumstats::infer_effect_column(
        data.table::copy(dt), on_ref_genome = FALSE, return_list = FALSE),
        "Effect/frq column(s) relate to A1 in the sumstat", fixed = TRUE)
    e <- data.table::copy(dt)
    data.table::setnames(e, c("A1", "A2"), c("A2", "A1"))
    ref_expect_dt(res, e)
    # FRQ_A2 is what MungeSumstats expects: nothing changes
    dt <- ref_ambig("FRQ_A2")
    expect_message(res <- MungeSumstats::infer_effect_column(
        data.table::copy(dt), on_ref_genome = FALSE, return_list = FALSE),
        "Effect/frq column(s) relate to A2 in the sumstat", fixed = TRUE)
    ref_expect_dt(res, dt)
})

test_that("infer_effect_column renames an ambiguous column that an unambiguous one duplicates", {
    dt <- ref_ambig("FRQ")
    dt[, EFFECT_ALLELE := A2]
    expect_message(res <- MungeSumstats::infer_effect_column(
        data.table::copy(dt), on_ref_genome = FALSE, return_list = FALSE),
        "Renaming ambiguous allele columns so they won't be used")
    expect_identical(names(res), c("SNP", "CHR", "BP", "A1", "A2_INPUTTED",
                                   "FRQ", "BETA", "P", "EFFECT_ALLELE"))
})

test_that("infer_effect_column without a reference check cannot infer", {
    dt <- ref_ambig("FRQ")
    expect_message(res <- MungeSumstats::infer_effect_column(
        data.table::copy(dt), on_ref_genome = FALSE, return_list = FALSE),
        "Can't infer allele columns from sumstats")
    ref_expect_dt(res, dt)
    expect_error(
        suppressMessages(MungeSumstats::infer_effect_column(
            data.table::copy(dt), on_ref_genome = FALSE,
            eff_on_minor_alleles = TRUE)),
        "on_ref_genome must equal TRUE to use eff_on_minor_alleles"
    )
})

#### load_snp_loc_data without the reference ####

test_that("load_snp_loc_data rejects a bad build, a mismatched tarball and a missing package", {
    expect_error(MungeSumstats::load_snp_loc_data("GRCh36", 155),
                 "`ref_genome` must be 'GRCh37' or 'GRCh38'.", fixed = TRUE)
    # the tarball is never opened: its name alone is checked
    expect_error(
        MungeSumstats::load_snp_loc_data(
            "GRCh37", 156,
            dbSNP_tarball = file.path(tempdir(), "dbSNP156_GRCh38.tar.gz")),
        "does not appear to be from the specified"
    )
    expect_error(
        suppressMessages(MungeSumstats::load_snp_loc_data("grch37", 999)),
        "Please install Bioconductor package 'SNPlocs.Hsapiens.dbSNP999.GRCh37'",
        fixed = TRUE
    )
    expect_message(
        try(MungeSumstats::load_snp_loc_data("GRCh37", 999, msg = "SNP"),
            silent = TRUE),
        "There is no SNP column found within the data.", fixed = TRUE
    )
})

#### get_genome_build(s) on small local tables ####

# Two builds of five SNPs. The GRCh38 table puts every SNP 1,000 bp further
# on, so a sumstats file matches one build only.
ref_build_37 <- data.table::data.table(
    SNP = paste0("rs60", 1:5), seqnames = factor(c("1", "1", "2", "3", "3")),
    pos = c(1000L, 2000L, 3000L, 4000L, 5000L)
)
ref_build_38 <- data.table::copy(ref_build_37)[, pos := pos + 1000L]

ref_mock_builds <- function(env = parent.frame()) {
    testthat::local_mocked_bindings(
        load_ref_genome_data = function(snps, ref_genome, ...) {
            tab <- if (toupper(ref_genome) == "GRCH37") ref_build_37 else
                ref_build_38
            out <- data.table::copy(tab[SNP %in% snps])
            data.table::setkey(out, SNP)
            out
        },
        .package = "MungeSumstats", .env = env
    )
}

ref_build_ss <- function(shift = 0L) {
    data.table::data.table(
        SNP = paste0("rs60", 1:5), CHR = c("1", "1", "2", "3", "3"),
        BP = c(1000L, 2000L, 3000L, 4000L, 5000L) + shift,
        A1 = "A", A2 = "G", P = 0.5
    )
}

test_that("get_genome_builds names each file's build by majority match", {
    ref_mock_builds()
    msgs <- testthat::capture_messages(res <- MungeSumstats::get_genome_builds(
        list(a = ref_build_ss(), b = ref_build_ss(1000L)),
        header_only = FALSE))
    expect_identical(res, list(a = "GRCH37", b = "GRCH38"))
    expect_true("GRCH37: 1 file(s)" %in% sub("\n$", "", msgs))
    expect_true("GRCH38: 1 file(s)" %in% sub("\n$", "", msgs))
})

test_that("get_genome_builds reads a path and can name the item from it", {
    ref_mock_builds()
    d <- unit_tempdir()
    p <- file.path(d, "study_two.tsv.gz")
    data.table::fwrite(ref_build_ss(1000L), p, sep = "\t")
    # a single item takes the path without mclapply
    res <- suppressMessages(MungeSumstats::get_genome_builds(
        list(x = p), names_from_paths = TRUE))
    expect_identical(res, list(study_two = "GRCH38"))
    res <- suppressMessages(MungeSumstats::get_genome_builds(list(x = p)))
    expect_identical(res, list(x = "GRCH38"))
})

test_that("get_genome_build stops on missing columns or matches, and warns on few matches", {
    ref_mock_builds()
    # the headers are already standard; skipping that step saves seconds
    gb <- function(...) {
        MungeSumstats:::get_genome_build(..., standardise_headers = FALSE)
    }
    no_bp <- ref_build_ss()[, BP := NULL]
    expect_error(suppressMessages(gb(no_bp)),
                 "SNP ID column (RS ID), CHR and BP (POSITION) columns are needed",
                 fixed = TRUE)
    # allele_match_ref returns the message rather than stopping
    out <- suppressMessages(gb(ref_build_ss()[, BP := NULL],
                               allele_match_ref = TRUE, ref_genome = "GRCh37"))
    expect_match(out, "columns are needed to infer the genome build",
                 fixed = TRUE)
    # mostly non-rs IDs: too few rows left to infer from
    bad <- ref_build_ss()[, SNP := c("rs601", "x2", "x3", "x4", "x5")]
    expect_error(suppressMessages(gb(bad)), "These contain too many")
    expect_error(suppressMessages(gb(ref_build_ss(7L))),
                 "No matches found in either reference genome")
    # 1 of 5 SNPs on GRCh37 (20%): no warning
    one_of_five <- ref_build_ss()[, BP := c(1000L, 1L, 2L, 3L, 4L)]
    msgs <- testthat::capture_messages(res <- gb(one_of_five))
    expect_identical(res, "GRCH37")
    expect_true("Inferred genome build: GRCH37\n" %in% msgs)
    expect_false(any(grepl("Less than 10%", msgs)))
    # 1 of 11 SNPs (9%): warning
    one_of_eleven <- data.table::data.table(
        SNP = c("rs601", paste0("rs7", 10:19)), CHR = "1",
        BP = c(1000L, 11:20), A1 = "A", A2 = "G", P = 0.5)
    msgs <- testthat::capture_messages(res <- gb(one_of_eleven))
    expect_identical(res, "GRCH37")
    expect_true(any(grepl("WARNING: Less than 10% of your sampled SNPs",
                          msgs, fixed = TRUE)))
})

#### check_no_rs_snp without a reference lookup ####

ref_run_no_rs <- function(ss, ...) {
    args <- ref_args(list(
        sumstats_dt = data.table::copy(ss), path = "",
        ref_genome = "GRCh37", snp_ids_are_rs_ids = TRUE, indels = TRUE,
        imputation_ind = FALSE, log_folder_ind = FALSE,
        check_save_out = NULL, tabix_index = FALSE, nThread = 1,
        log_files = list(), dbSNP = 155, dbSNP_tarball = NULL
    ), list(...))
    # as.numeric() on non-numeric IDs warns "NAs introduced by coercion"
    suppressWarnings(do.call(MungeSumstats:::check_no_rs_snp, args))
}

test_that("check_no_rs_snp renames a SNP column that holds no rs IDs to ID", {
    ss <- unit_sumstats(SNP = c("a", "b", "c"))
    res <- ref_run_no_rs(ss)
    expected <- data.table::copy(ss)
    data.table::setnames(expected, "SNP", "ID")
    ref_expect_dt(res$sumstats_dt, expected)
    # snp_ids_are_rs_ids = FALSE renames real rs IDs too
    ss <- unit_sumstats()
    res <- ref_run_no_rs(ss, snp_ids_are_rs_ids = FALSE)
    expected <- data.table::copy(ss)
    data.table::setnames(expected, "SNP", "ID")
    ref_expect_dt(res$sumstats_dt, expected)
})

test_that("check_no_rs_snp splits extra text after an rs ID into SNP_INFO", {
    ss <- unit_sumstats(SNP = c("rs1:100:A:G", "rs2", "rs3:x"))
    expect_message(res <- ref_run_no_rs(ss),
                   "2 SNP IDs contain other information in the same column.")
    # rows without extra text first, then the split rows
    expected <- unit_sumstats()[c(2, 1, 3)]
    expected[, SNP_INFO := c(NA, "100:A:G", "x")]
    ref_expect_dt(res$sumstats_dt, expected)
})

test_that("check_no_rs_snp drops and logs malformed IDs when CHR/BP are absent", {
    ss <- unit_sumstats(SNP = c("rs1", "foo", NA, "rs4"),
                        CHR = NULL, BP = NULL,
                        A1 = c("A", "C", "G", "T"), A2 = c("G", "T", "A", "C"),
                        BETA = c(0.1, 0.2, 0.3, 0.4), SE = 0.01, P = 0.5)
    cso <- ref_save_out()
    msgs <- testthat::capture_messages(res <- ref_run_no_rs(
        ss, log_folder_ind = TRUE, check_save_out = cso))
    expect_true(any(grepl(
        "2 SNP IDs are not correctly formatted and will be removed.",
        msgs, fixed = TRUE)))
    ref_expect_dt(res$sumstats_dt, ss[c(1, 4)])
    path <- file.path(cso$log_folder, "snp_missing_rs.tsv.gz")
    expect_identical(res$log_files, list(snp_missing_rs = path))
    expect_identical(readLines(path), c(
        "SNP\tA1\tA2\tBETA\tSE\tP",
        "foo\tC\tT\t0.2\t0.01\t0.5",
        "NA\tG\tA\t0.3\t0.01\t0.5"))
})
