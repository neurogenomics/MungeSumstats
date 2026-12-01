# Unit tests for header standardisation and the column-structure checks:
# standardise_header, check_multi_gwas, check_multi_rs_snp,
# check_allele_merge, check_four_step_col, check_two_step_col,
# make_allele_upper, check_vital_col, check_col_order, check_dup_col,
# column_dictionary, add_col, drop_duplicate_cols and drop_duplicate_rows.
# None of these needs a reference package.

io_map <- function() MungeSumstats:::sumstatsColHeaders

test_that("standardise_header maps synonyms and upper-cases the rest", {
    dt <- data.table::data.table(rsid = "rs1", chromosome = 1L,
                                 base_pair_location = 10L, p_value = 0.5,
                                 Extra = "x")
    expect_message(
        out <- MungeSumstats::standardise_header(dt),
        "Standardising column headers")
    expect_identical(names(out), "sumstats_dt")
    expect_identical(out$sumstats_dt, data.table::data.table(
        SNP = "rs1", CHR = 1L, BP = 10L, P = 0.5, EXTRA = "x"))
    # The same function under its long name.
    dt <- data.table::data.table(rsid = "rs1", Extra = "x")
    out <- suppressMessages(
        MungeSumstats:::standardise_sumstats_column_headers_crossplatform(
            dt, return_list = FALSE))
    expect_identical(names(out), c("SNP", "EXTRA"))
})

test_that("standardise_header keeps an unmapped name's case on request", {
    dt <- data.table::data.table(rsid = "rs1", Extra = "x", p_value = 0.5)
    out <- suppressMessages(MungeSumstats::standardise_header(
        dt, uppercase_unmapped = FALSE, return_list = FALSE))
    expect_identical(names(out), c("SNP", "Extra", "P"))
})

test_that("standardise_header does not rename onto a column that exists", {
    dt <- data.table::data.table(P = 0.1, PVAL = 0.2)
    out <- suppressMessages(
        MungeSumstats::standardise_header(dt, return_list = FALSE))
    expect_identical(names(out), c("P", "PVAL"))
    expect_identical(out$PVAL, 0.2)
})

test_that("standardise_header reads A0/A1 as ref/alt", {
    dt <- data.table::data.table(A0 = "A", A1 = "G")
    out <- suppressMessages(
        MungeSumstats::standardise_header(dt, return_list = FALSE))
    expect_identical(out, data.table::data.table(A1 = "A", A2 = "G"))
    # With A2 present too, the input A2 is kept aside.
    dt <- data.table::data.table(A0 = "A", A1 = "G", A2 = "T")
    out <- suppressMessages(
        MungeSumstats::standardise_header(dt, return_list = FALSE))
    expect_identical(out, data.table::data.table(A1 = "A", A2 = "G",
                                                 A2_from_input = "T"))
    # convert_A0 = FALSE leaves the mapped A* name.
    dt <- data.table::data.table(A0 = "A", A1 = "G")
    out <- suppressMessages(MungeSumstats::standardise_header(
        dt, convert_A0 = FALSE, return_list = FALSE))
    expect_identical(names(out), c("A*", "A1"))
})

test_that("standardise_header takes a lower-case user mapping file", {
    map <- data.frame(uncorrected = c("my_snp", "my_pvalue"),
                      corrected = c("SNP", "P"))
    dt <- data.table::data.table(My_Snp = "rs1", MY_PVALUE = 0.5, q = 1)
    out <- suppressMessages(MungeSumstats::standardise_header(
        dt, mapping_file = map, return_list = FALSE))
    expect_identical(out, data.table::data.table(SNP = "rs1", P = 0.5,
                                                 Q = 1))
    # The caller's mapping file is not changed.
    expect_identical(map$uncorrected, c("my_snp", "my_pvalue"))
})

test_that("check_multi_gwas does nothing with one P column or when told to ignore", {
    dt <- data.table::data.table(SNP = "rs1", P = 0.1, BETA = 1)
    out <- suppressMessages(MungeSumstats:::check_multi_gwas(
        data.table::copy(dt), path = "", analysis_trait = NULL,
        ignore_multi_trait = FALSE, mapping_file = io_map()))
    expect_identical(out, list(sumstats_dt = dt))
    dt <- data.table::data.table(SNP = "rs1", P_T1 = 0.1, P_T2 = 0.2)
    expect_silent(out <- MungeSumstats:::check_multi_gwas(
        data.table::copy(dt), path = "", analysis_trait = NULL,
        ignore_multi_trait = TRUE, mapping_file = io_map()))
    expect_identical(out$sumstats_dt, dt)
})

test_that("check_multi_gwas needs a valid analysis_trait for several traits", {
    dt <- data.table::data.table(SNP = "rs1", P_T1 = 0.1, P_T2 = 0.2)
    f <- function(trait) {
        suppressMessages(MungeSumstats:::check_multi_gwas(
            data.table::copy(dt), path = "", analysis_trait = trait,
            ignore_multi_trait = FALSE, mapping_file = io_map()))
    }
    expect_error(f(NULL), "Inputted analysis_trait not one of these traits")
    expect_error(f("T3"), "Inputted analysis_trait not one of these traits")
    expect_message(
        MungeSumstats:::check_multi_gwas(
            data.table::copy(dt), path = "", analysis_trait = "T1",
            ignore_multi_trait = FALSE, mapping_file = io_map()),
        "Multiple traits found in sumstats file only one of which can be analysed: \nT1, T2")
})

test_that("check_multi_gwas renames the chosen trait's columns", {
    dt <- data.table::data.table(
        SNP = "rs1", BETA = 9, P_T1 = 0.1, BETA_T1 = 1, P_T2 = 0.2,
        BETA_T2 = 2)
    out <- suppressMessages(MungeSumstats:::check_multi_gwas(
        dt, path = "", analysis_trait = "t1", ignore_multi_trait = FALSE,
        mapping_file = io_map()))
    # The existing BETA is kept aside as BETA_INPUT; the T2 columns stay.
    expect_identical(out$sumstats_dt, data.table::data.table(
        SNP = "rs1", BETA_INPUT = 9, P = 0.1, BETA = 1, P_T2 = 0.2,
        BETA_T2 = 2))
})

test_that("check_multi_gwas takes a single trait without being asked", {
    dt <- data.table::data.table(SNP = "rs1", P.T1 = 0.1, Z.T1 = 1)
    expect_message(
        out <- MungeSumstats:::check_multi_gwas(
            dt, path = "", analysis_trait = NULL,
            ignore_multi_trait = FALSE, mapping_file = io_map()),
        "A single multi-trait was found in sumstats file: \nT1")
    expect_identical(out$sumstats_dt,
                     data.table::data.table(SNP = "rs1", P = 0.1, Z = 1))
})

io_multi_rs <- function(SNP, ...) {
    d <- unit_tempdir(env = parent.frame())
    check_save_out <- list(log_folder = d, extension = ".tsv", sep = "\t")
    res <- MungeSumstats:::check_multi_rs_snp(
        sumstats_dt = data.table::data.table(SNP = SNP, P = seq_along(SNP)),
        path = "", check_save_out = check_save_out, tabix_index = FALSE,
        nThread = 1, log_files = list(), ...)
    res$dir <- d
    res
}

test_that("check_multi_rs_snp keeps the first RSID of a row", {
    snps <- c("rs1;rs9", "rs2", "rs3, rs8", "rs4_rs7")
    expect_message(
        res <- io_multi_rs(snps, remove_multi_rs_snp = FALSE,
                           imputation_ind = FALSE, log_folder_ind = TRUE),
        "^3 SNPs found with multiple RSIDs on one row, the first will be taken")
    expect_identical(res$sumstats_dt, data.table::data.table(
        SNP = c("rs1", "rs2", "rs3", "rs4"), P = 1:4))
    # Nothing is dropped, so no log is written.
    expect_identical(res$log_files, list())
    expect_identical(list.files(res$dir), character(0))
})

test_that("check_multi_rs_snp marks converted rows when imputation_ind is TRUE", {
    res <- suppressMessages(io_multi_rs(
        c("rs1;rs9", "rs2"), remove_multi_rs_snp = FALSE,
        imputation_ind = TRUE, log_folder_ind = FALSE))
    expect_identical(res$sumstats_dt, data.table::data.table(
        SNP = c("rs1", "rs2"), P = 1:2, convert_multi_rs_SNP = c(TRUE, NA)))
})

test_that("check_multi_rs_snp removes multi-RSID rows and logs them", {
    expect_message(
        res <- io_multi_rs(c("rs1;rs9", "rs2", "rs3, rs8"),
                           remove_multi_rs_snp = TRUE,
                           imputation_ind = FALSE, log_folder_ind = TRUE),
        "^2 SNPs found with multiple RSIDs on one row, these will be removed")
    expect_identical(res$sumstats_dt,
                     data.table::data.table(SNP = "rs2", P = 2L))
    log_path <- file.path(res$dir, "snp_multi_rs_one_row.tsv")
    expect_identical(res$log_files, list(snp_multi_rs_one_row = log_path))
    expect_identical(readLines(log_path),
                     c("SNP\tP", "rs1;rs9\t1", "rs3, rs8\t3"))
})

test_that("check_multi_rs_snp leaves single RSIDs alone", {
    dt <- data.table::data.table(SNP = c("rs1", "rs2"), P = 1:2)
    expect_message(
        out <- MungeSumstats:::check_multi_rs_snp(
            data.table::copy(dt), path = "", remove_multi_rs_snp = TRUE,
            imputation_ind = TRUE, log_folder_ind = TRUE,
            check_save_out = list(), tabix_index = FALSE, nThread = 1,
            log_files = list(a = "x")),
        "Checking for multiple RSIDs on one row")
    expect_identical(out, list(sumstats_dt = dt, log_files = list(a = "x")))
})

test_that("check_allele_merge splits a combined allele column", {
    dt <- data.table::data.table(SNP = c("rs1", "rs2"),
                                 ALLELES = c("A/G", "c/t"), P = 1:2)
    expect_message(
        out <- MungeSumstats:::check_allele_merge(dt, path = ""),
        "Column ALLELES has been separated into the columns A1, A2")
    expect_identical(out$sumstats_dt, data.table::data.table(
        SNP = c("rs1", "rs2"), P = 1:2, A1 = c("A", "c"), A2 = c("G", "t")))
})

test_that("check_allele_merge uses the column name for the allele order", {
    dt <- data.table::data.table(SNP = "rs1", `A2:A1` = "G:A")
    out <- suppressMessages(MungeSumstats:::check_allele_merge(dt, path = ""))
    expect_identical(out$sumstats_dt,
                     data.table::data.table(SNP = "rs1", A2 = "G", A1 = "A"))
    # A "<" splitter means A2 then A1.
    dt <- data.table::data.table(SNP = "rs1", ALLELES = "G<A")
    out <- suppressMessages(MungeSumstats:::check_allele_merge(dt, path = ""))
    expect_identical(out$sumstats_dt,
                     data.table::data.table(SNP = "rs1", A2 = "G", A1 = "A"))
    dt <- data.table::data.table(SNP = "rs1", ALLELES = "A>G")
    out <- suppressMessages(MungeSumstats:::check_allele_merge(dt, path = ""))
    expect_identical(out$sumstats_dt,
                     data.table::data.table(SNP = "rs1", A1 = "A", A2 = "G"))
})

test_that("check_allele_merge keeps the highest-sorting of two allele columns", {
    dt <- data.table::data.table(SNP = "rs1", ALLELES_HG18 = "A/G",
                                 ALLELES_HG19 = "C/T")
    expect_message(
        out <- MungeSumstats:::check_allele_merge(dt, path = ""),
        "The column ALLELES_HG19 will be kept whereas the column\\(s\\) ALLELES_HG18 will be removed")
    expect_identical(out$sumstats_dt,
                     data.table::data.table(SNP = "rs1", A1 = "C", A2 = "T"))
})

test_that("check_allele_merge leaves a table without a merged column alone", {
    dt <- data.table::data.table(SNP = "rs1", A1 = "A", A2 = "G", P = 0.1)
    out <- suppressMessages(MungeSumstats:::check_allele_merge(
        data.table::copy(dt), path = ""))
    expect_identical(out, list(sumstats_dt = dt))
})

test_that("check_four_step_col splits CHR:BP:A2:A1 by the column name", {
    dt <- data.table::data.table(`CHR:BP:A2:A1` = c("1:100:G:A", "2:200:T:C"),
                                 P = c(0.1, 0.2))
    expect_message(
        out <- MungeSumstats:::check_four_step_col(dt, path = ""),
        "Column CHR:BP:A2:A1 has been separated into the columns CHR, BP, A2, A1")
    expect_identical(out$sumstats_dt, data.table::data.table(
        P = c(0.1, 0.2), CHR = c(1L, 2L), BP = c(100L, 200L),
        A2 = c("G", "T"), A1 = c("A", "C")))
})

test_that("check_four_step_col falls back to CHR, BP, A1, A2", {
    dt <- data.table::data.table(ID = "1:100:G:A", P = 0.1)
    out <- suppressMessages(MungeSumstats:::check_four_step_col(dt, path = ""))
    expect_identical(out$sumstats_dt, data.table::data.table(
        P = 0.1, CHR = 1L, BP = 100L, A1 = "G", A2 = "A"))
})

test_that("check_four_step_col places alleles by an existing allele column", {
    # A1 holds "A", which is the fourth field, so the order is CHR:BP:A2:A1.
    dt <- data.table::data.table(ID = "1:100:G:A", A1 = "A")
    out <- suppressMessages(MungeSumstats:::check_four_step_col(dt, path = ""))
    expect_identical(out$sumstats_dt, data.table::data.table(
        A1 = "A", CHR = 1L, BP = 100L, A2 = "G"))
    dt <- data.table::data.table(ID = "1:100:G:A", A2 = "G")
    out <- suppressMessages(MungeSumstats:::check_four_step_col(dt, path = ""))
    expect_identical(out$sumstats_dt, data.table::data.table(
        A2 = "G", CHR = 1L, BP = 100L, A1 = "A"))
})

test_that("check_four_step_col leaves other tables alone", {
    dt <- data.table::data.table(SNP = "rs1", ID = "1:100", P = 0.1)
    out <- MungeSumstats:::check_four_step_col(data.table::copy(dt),
                                               path = "")
    expect_identical(out, list(sumstats_dt = dt))
})

test_that("check_two_step_col splits CHR:BP and keeps two fields", {
    dt <- data.table::data.table(SNP = c("rs1", "rs2"),
                                 MARKER = c("1:100", "16:2000:extra"))
    expect_message(
        out <- MungeSumstats:::check_two_step_col(dt, path = ""),
        "Column MARKER has been separated into the columns CHR, BP")
    expect_identical(out$sumstats_dt, data.table::data.table(
        SNP = c("rs1", "rs2"), CHR = c(1L, 16L), BP = c(100L, 2000L)))
    dt <- data.table::data.table(BP_CHR = "100:1")
    out <- suppressMessages(MungeSumstats:::check_two_step_col(dt, path = ""))
    expect_identical(out$sumstats_dt,
                     data.table::data.table(BP = 100L, CHR = 1L))
    dt <- data.table::data.table(SNP = "rs1", P = 0.1)
    expect_identical(
        MungeSumstats:::check_two_step_col(data.table::copy(dt), path = ""),
        list(sumstats_dt = dt))
})

test_that("check_two_step_col keeps the highest-sorting of two CHR:BP columns", {
    dt <- data.table::data.table(POSHG18 = "1:100", POSHG19 = "2:200")
    expect_message(
        out <- MungeSumstats:::check_two_step_col(dt, path = ""),
        "The column POSHG19 will be kept")
    expect_identical(out$sumstats_dt,
                     data.table::data.table(CHR = 2L, BP = 200L))
})

test_that("make_allele_upper upper-cases A1 and A2 only", {
    dt <- data.table::data.table(SNP = "rs1", A1 = "a", A2 = "g", X = "c")
    expect_message(
        out <- MungeSumstats:::make_allele_upper(dt, log_files = list(k = 1)),
        "Checking A1 is uppercase")
    expect_identical(out, list(
        sumstats_dt = data.table::data.table(SNP = "rs1", A1 = "A", A2 = "G",
                                             X = "c"),
        log_files = list(k = 1)))
    dt <- data.table::data.table(SNP = "rs1")
    expect_silent(out <- MungeSumstats:::make_allele_upper(dt, list()))
    expect_identical(out$sumstats_dt, data.table::data.table(SNP = "rs1"))
})

test_that("check_vital_col names the first missing vital column", {
    full <- c("SNP", "CHR", "BP", "P", "A1", "A2")
    make <- function(cols) {
        data.table::as.data.table(stats::setNames(as.list(seq_along(cols)),
                                                  cols))
    }
    expect_null(MungeSumstats:::check_vital_col(make(full)))
    for (col in full) {
        expect_error(
            MungeSumstats:::check_vital_col(make(setdiff(full, col))),
            paste0("Cannot find a ", col, " column in GWAS sumstats"),
            info = col)
    }
    expect_error(MungeSumstats:::check_vital_col(make(c("P", "A1"))),
                 "Cannot find a SNP column")
})

test_that("check_col_order puts SNP, CHR, BP, A1, A2 first and keeps the rest in order", {
    dt <- data.table::data.table(P = 1, A2 = "G", Z = 2, SNP = "rs1",
                                 BP = 3L, A1 = "A", SE = 4, CHR = "1")
    expect_message(
        out <- MungeSumstats:::check_col_order(dt, path = ""),
        "Reordering so the fourth and fifth columns are A1 and A2")
    expect_identical(names(out$sumstats_dt),
                     c("SNP", "CHR", "BP", "A1", "A2", "P", "Z", "SE"))
    # Without both alleles only SNP, CHR and BP move.
    dt <- data.table::data.table(P = 1, A1 = "A", BP = 3L, SNP = "rs1",
                                 CHR = "1")
    out <- suppressMessages(MungeSumstats:::check_col_order(dt, path = ""))
    expect_identical(names(out$sumstats_dt),
                     c("SNP", "CHR", "BP", "P", "A1"))
    # A table already in order is left alone, silently.
    dt <- data.table::data.table(SNP = "rs1", CHR = "1", BP = 3L, A1 = "A",
                                 A2 = "G", P = 1)
    expect_silent(out <- MungeSumstats:::check_col_order(dt, path = ""))
    expect_identical(names(out$sumstats_dt),
                     c("SNP", "CHR", "BP", "A1", "A2", "P"))
})

test_that("check_dup_col keeps the first of each duplicated name", {
    dt <- data.table::data.table(SNP = "rs1", P = 0.1, P = 0.2, BETA = 1,
                                 SNP = "rs9", check.names = FALSE)
    expect_message(
        out <- MungeSumstats:::check_dup_col(dt, path = ""),
        "There are 2 duplicated columns which will be removed")
    expect_identical(out$sumstats_dt,
                     data.table::data.table(SNP = "rs1", P = 0.1, BETA = 1))
    dt <- data.table::data.table(SNP = "rs1", P = 0.1)
    out <- suppressMessages(MungeSumstats:::check_dup_col(
        data.table::copy(dt), path = ""))
    expect_identical(out, list(sumstats_dt = dt))
})

test_that("drop_duplicate_cols and drop_duplicate_rows drop repeats", {
    dt <- data.table::data.table(a = 1, b = 2, a = 3, check.names = FALSE)
    expect_message(MungeSumstats:::drop_duplicate_cols(dt),
                   "Dropping 1 duplicate column\\(s\\)")
    expect_identical(dt, data.table::data.table(a = 1, b = 2))
    expect_null(MungeSumstats:::drop_duplicate_cols(dt))

    dt <- data.table::data.table(a = c(1, 1, 2, 1), b = c("x", "x", "y", "z"))
    expect_message(out <- MungeSumstats:::drop_duplicate_rows(dt),
                   "Dropped 1 duplicate rows")
    expect_identical(out, data.table::data.table(a = c(1, 2, 1),
                                                 b = c("x", "y", "z")))
    expect_silent(out2 <- MungeSumstats:::drop_duplicate_rows(out))
    expect_identical(out2, out)
})

test_that("add_col says whether to write a column", {
    dt <- data.table::data.table(Z = 1)
    expect_true(MungeSumstats:::add_col(dt, "N"))
    expect_message(expect_false(MungeSumstats:::add_col(dt, "Z")),
                   "Z already exists \\(keeping original\\)")
    expect_message(expect_true(MungeSumstats:::add_col(dt, "Z",
                                                       force_new = TRUE)),
                   "Z already exists \\(replacing\\)")
})

test_that("column_dictionary maps each header to its position", {
    d <- unit_tempdir()
    p <- file.path(d, "in.tsv")
    writeLines(c("SNP\tCHR\tBP\tP", "rs1\t1\t100\t0.5", "rs2\t1\t200\t0.1"),
               p)
    expect_identical(
        suppressMessages(MungeSumstats:::column_dictionary(p)),
        c(SNP = 1L, CHR = 2L, BP = 3L, P = 4L))
})
