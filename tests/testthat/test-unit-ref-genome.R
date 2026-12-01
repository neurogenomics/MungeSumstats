# format_sumstats steps that use the GRCh37 reference (dbSNP 155, hs37d5).
#
# Cost: in one R process the first SNPlocs access takes about 100 s and each
# BSgenome::snpsById() call about 110 s more. So this file makes exactly one
# real snpsById() lookup: one format_sumstats() run with every reference
# step at its default (ref_run(), cached for the whole file). That run
# records what load_ref_genome_data() returned. The other format_sumstats()
# calls replay that table through a mock of load_ref_genome_data(), after a
# test checks it against the oracle below. Position lookups
# (BSgenome::snpsByOverlaps, used to impute SNP IDs) stay real; they are fast
# once SNPlocs has been opened.

#### Oracle ####

# Twelve SNPs from inst/extdata/eduAttainOkbay.txt. CHR and BP are the
# file's GRCh37 positions. ref and alt were read outside MungeSumstats on
# 2026-12-01 with BSgenome::snpsByOverlaps(SNPlocs.Hsapiens.dbSNP155.GRCh37,
# <these positions>, genome = BSgenome.Hsapiens.1000genomes.hs37d5); each
# position holds exactly one dbSNP 155 SNP. A test below re-reads CHR/BP
# from the file and ref from the hs37d5 sequence.
ref_oracle <- data.table::data.table(
    SNP = c("rs1007883", "rs1008078", "rs1043209", "rs10496091",
            "rs12646808", "rs13402908", "rs3101246", "rs8005528",
            "rs9320913", "rs12987662", "rs2456973", "rs17119973"),
    CHR = c(16L, 1L, 14L, 2L, 4L, 2L, 4L, 14L, 6L, 2L, 12L, 14L),
    BP = c(51163406L, 91189731L, 23373986L, 61482261L, 3249828L,
           100333377L, 42649935L, 27098611L, 98584733L, 100821548L,
           56416928L, 84913111L),
    ref = c("T", "C", "G", "G", "T", "T", "G", "A", "C", "C", "A", "G"),
    alt = c("C", "T", "A", "A", "C", "C", "T", "C", "A", "A,T", "C,G", "A"),
    ambig = c("Y", "Y", "R", "R", "Y", "Y", "K", "M", "M", "H", "V", "R")
)

# The input alleles, chosen per SNP:
# - "keep": NEA is the reference base, EA the alternative;
# - "flip": EA is the reference base, so the row must be flipped;
# - rs12987662 (flip) and rs2456973 (keep) have two alternative alleles,
#   so bi_allelic_filter drops them;
# - rs17119973 is given C/T, which match neither G nor A.
ref_design <- data.table::data.table(
    SNP = ref_oracle$SNP,
    NEA = c("T", "T", "G", "A", "T", "C", "G", "A", "A", "A", "A", "C"),
    EA = c("C", "C", "A", "G", "C", "T", "T", "C", "C", "C", "C", "T")
)
ref_flip_snps <- c("rs1008078", "rs10496091", "rs13402908", "rs9320913",
                   "rs12987662")
ref_multi_snps <- c("rs12987662", "rs2456973")
ref_neither_snp <- "rs17119973"

# Input table: values from eduAttainOkbay.txt, alleles from ref_design, Z by
# hand as BETA/SE. Rows are in oracle order, not sorted by position.
ref_input <- function() {
    e <- data.table::fread(system.file("extdata", "eduAttainOkbay.txt",
                                       package = "MungeSumstats"))
    e <- e[match(ref_oracle$SNP, e$MarkerName)]
    data.table::data.table(
        SNP = e$MarkerName, CHR = e$CHR, BP = e$POS,
        NEA = ref_design$NEA, EA = ref_design$EA,
        FRQ = e$EAF, BETA = e$Beta, SE = e$SE, Z = e$Beta / e$SE,
        P = e$Pval
    )
}

# What the formatted table should hold, worked out from the oracle:
# rename NEA/EA to A1/A2, flip rows whose A2 is the reference base (swap
# alleles, negate BETA and Z, FRQ -> 1 - FRQ), drop rows matching neither
# allele, drop SNPs with more than one alternative allele, sort by CHR then
# BP. CHR comes back as character.
ref_expected <- function(dt = ref_input(), drop_neither = TRUE,
                         flip_z = TRUE, flip_frq = TRUE, drop_multi = TRUE) {
    e <- data.table::copy(dt)
    if ("NEA" %in% names(e)) {
        data.table::setnames(e, c("NEA", "EA"), c("A1", "A2"))
    }
    ref <- ref_oracle$ref[match(e$SNP, ref_oracle$SNP)]
    alt_n <- lengths(strsplit(ref_oracle$alt[match(e$SNP, ref_oracle$SNP)],
                              ","))
    neither <- e$A1 != ref & e$A2 != ref
    flip <- which(e$A2 == ref)
    a1 <- e$A1[flip]
    e$A1[flip] <- e$A2[flip]
    e$A2[flip] <- a1
    e$BETA[flip] <- -e$BETA[flip]
    if (flip_z && "Z" %in% names(e)) e$Z[flip] <- -e$Z[flip]
    if (flip_frq) e$FRQ[flip] <- 1 - e$FRQ[flip]
    keep <- rep(TRUE, nrow(e))
    if (drop_neither) keep <- keep & !neither
    if (drop_multi) keep <- keep & alt_n == 1
    e <- e[keep]
    e[, CHR := as.character(CHR)]
    e[order(as.integer(CHR), BP)]
}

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

#### The one real reference run, shared by the file ####

ref_state <- new.env(parent = emptyenv())

ref_run <- function() {
    skip_without_ref37()
    if (is.null(ref_state$tried)) {
        ref_state$tried <- TRUE
        d <- tempfile("ref_real_")
        dir.create(d)
        withr::defer(unlink(d, recursive = TRUE), testthat::teardown_env())
        real <- MungeSumstats:::load_ref_genome_data
        loaded <- list()
        testthat::local_mocked_bindings(
            load_ref_genome_data = function(...) {
                out <- real(...)
                loaded[[length(loaded) + 1]] <<- data.table::copy(out)
                out
            },
            .package = "MungeSumstats"
        )
        ref_state$save_path <- file.path(d, "formatted.tsv.gz")
        ref_state$log_folder <- file.path(d, "logs")
        ref_state$msgs <- testthat::capture_messages(
            ref_state$res <- MungeSumstats::format_sumstats(
                path = ref_input(), ref_genome = "GRCh37", dbSNP = 155,
                nThread = 1, save_path = ref_state$save_path,
                log_folder = ref_state$log_folder, log_folder_ind = TRUE,
                return_data = TRUE
            )
        )
        ref_state$loaded <- loaded
    }
    if (is.null(ref_state$res)) skip("the shared reference run failed")
    ref_state
}

# A stand-in for load_ref_genome_data() that returns rows of the table the
# real run loaded. load_snp_loc_data() still runs, so the build, dbSNP and
# tarball checks behave as they do for real.
ref_mock_loader <- function(env = parent.frame()) {
    cache <- ref_run()$loaded[[1]]
    testthat::local_mocked_bindings(
        load_ref_genome_data = function(snps, ref_genome, dbSNP = 155,
                                        dbSNP_tarball = NULL, msg = NULL,
                                        chr_filt = NULL) {
            MungeSumstats::load_snp_loc_data(ref_genome, dbSNP,
                                             dbSNP_tarball, msg)
            out <- data.table::copy(cache[SNP %in% snps])
            data.table::setkey(out, SNP)
            out
        },
        .package = "MungeSumstats", .env = env
    )
}

# format_sumstats() with every reference step at its default, the mocked
# loader, a fresh save path and quiet output.
ref_format <- function(path, ..., env = parent.frame()) {
    ref_mock_loader(env)
    args <- list(path = path, ref_genome = "GRCh37", dbSNP = 155,
                 nThread = 1, return_data = TRUE,
                 save_path = file.path(unit_tempdir(env), "out.tsv.gz"))
    over <- list(...)
    args[names(over)] <- over
    suppressMessages(suppressWarnings(
        do.call(MungeSumstats::format_sumstats, args)))
}

#### The oracle and load_ref_genome_data ####

test_that("the oracle matches eduAttainOkbay.txt and the hs37d5 sequence", {
    skip_without_ref37()
    e <- data.table::fread(system.file("extdata", "eduAttainOkbay.txt",
                                       package = "MungeSumstats"))
    e <- e[match(ref_oracle$SNP, e$MarkerName)]
    expect_identical(e$CHR, ref_oracle$CHR)
    expect_identical(e$POS, ref_oracle$BP)
    genome <- BSgenome.Hsapiens.1000genomes.hs37d5::BSgenome.Hsapiens.1000genomes.hs37d5
    bases <- as.character(BSgenome::getSeq(
        genome, as.character(ref_oracle$CHR), ref_oracle$BP, ref_oracle$BP))
    expect_identical(unname(bases), ref_oracle$ref)
})

test_that("load_ref_genome_data returns the oracle's alleles, keyed on SNP", {
    st <- ref_run()
    # one lookup: the rsids loaded by check_on_ref_genome are reused by the
    # allele flip and bi-allelic checks
    expect_length(st$loaded, 1)
    rs <- st$loaded[[1]]
    expect_identical(names(rs), c("seqnames", "pos", "strand", "SNP",
                                  "alleles_as_ambig", "genome_compat",
                                  "ref_allele", "alt_alleles"))
    expect_identical(data.table::key(rs), "SNP")
    o <- ref_oracle[order(SNP)]
    expect_identical(rs$SNP, o$SNP)
    expect_identical(as.character(rs$seqnames), as.character(o$CHR))
    expect_identical(rs$pos, o$BP)
    expect_identical(rs$ref_allele, o$ref)
    expect_identical(vapply(rs$alt_alleles, paste, "", collapse = ","), o$alt)
    expect_identical(rs$alleles_as_ambig, o$ambig)
    expect_true(all(rs$genome_compat))
    expect_s3_class(rs$seqnames, "factor")
})

test_that("load_snp_loc_data returns the installed dbSNP 155 GRCh37 object", {
    skip_without_ref37()
    expect_message(
        x <- MungeSumstats::load_snp_loc_data("grch37", 155),
        "Loading SNPlocs data for build 155 on GRCH37.", fixed = TRUE
    )
    expect_identical(
        x, SNPlocs.Hsapiens.dbSNP155.GRCh37::SNPlocs.Hsapiens.dbSNP155.GRCh37)
})

#### format_sumstats with every reference step at its default ####

test_that("default reference steps flip, drop and sort exactly the expected rows", {
    st <- ref_run()
    expected <- ref_expected()
    ref_expect_dt(st$res$sumstats, expected)
    expect_identical(
        vapply(st$res$sumstats, function(x) class(x)[1], ""),
        c(SNP = "character", CHR = "character", BP = "integer",
          A1 = "character", A2 = "character", FRQ = "numeric",
          BETA = "numeric", SE = "numeric", Z = "numeric", P = "numeric"))
    msgs <- st$msgs
    has <- function(x) any(grepl(x, msgs, fixed = TRUE))
    expect_true(has(paste("There are 1 SNPs where neither A1 nor A2 match",
                          "the reference genome. These will be removed.")))
    expect_true(has(
        "There are 5 SNPs where A1 doesn't match the reference genome."))
    expect_true(has("2 SNPs are non-biallelic. These will be removed."))
    # every SNP is on the reference: nothing is corrected or removed there
    expect_false(has("SNPs are not on the reference genome"))
})

test_that("the default reference run writes the same rows to save_path", {
    st <- ref_run()
    expected <- ref_expected()
    lines <- readLines(st$save_path)
    expect_identical(lines[1],
                     "SNP\tCHR\tBP\tA1\tA2\tFRQ\tBETA\tSE\tZ\tP")
    expect_length(lines, nrow(expected) + 1L)
    written <- data.table::fread(st$save_path,
                                 colClasses = list(character = "CHR"))
    expect_equal(ref_plain(written), ref_plain(expected), tolerance = 1e-12)
})

test_that("the default reference run logs the mismatched and the multi-allelic rows", {
    st <- ref_run()
    log_dir <- st$log_folder
    expect_identical(sort(list.files(log_dir)),
                     c("alleles_dont_match_ref_gen.tsv.gz",
                       "snp_bi_allelic.tsv.gz"))
    expect_identical(
        st$res$log_files,
        list(alleles_dont_match_ref_gen =
                 file.path(log_dir, "alleles_dont_match_ref_gen.tsv.gz"),
             snp_bi_allelic = file.path(log_dir, "snp_bi_allelic.tsv.gz")))
    inp <- ref_input()
    data.table::setnames(inp, c("NEA", "EA"), c("A1", "A2"))
    # the mismatch log is written before any flip: input values plus the
    # reference base and an empty match_type
    mismatch <- data.table::fread(st$res$log_files$alleles_dont_match_ref_gen)
    expect_identical(names(mismatch), c(names(inp), "ref_gen_allele",
                                        "match_type"))
    expect_identical(mismatch$SNP, ref_neither_snp)
    expect_identical(mismatch$ref_gen_allele, "G")
    expect_true(is.na(mismatch$match_type))
    expect_equal(ref_plain(mismatch[, names(inp), with = FALSE]),
                 ref_plain(inp[SNP == ref_neither_snp]), tolerance = 1e-12)
    # the bi-allelic log is written after the flip, in SNP order
    multi <- data.table::fread(st$res$log_files$snp_bi_allelic,
                               colClasses = list(character = "CHR"))
    expected <- ref_expected(drop_multi = FALSE)[SNP %in% ref_multi_snps]
    expected <- expected[order(SNP)]
    expect_equal(ref_plain(multi), ref_plain(expected), tolerance = 1e-12)
})

#### Each reference argument away from its default (loader mocked) ####

test_that("reference steps switched off keep every row unflipped", {
    skip_without_ref37()
    res <- ref_format(ref_input(), on_ref_genome = FALSE,
                      infer_eff_direction = FALSE, allele_flip_check = FALSE,
                      bi_allelic_filter = FALSE)
    inp <- ref_input()
    data.table::setnames(inp, c("NEA", "EA"), c("A1", "A2"))
    inp[, CHR := as.character(CHR)]
    ref_expect_dt(res, inp[order(as.integer(CHR), BP)])
})

test_that("allele_flip_drop, allele_flip_z and allele_flip_frq FALSE", {
    res <- ref_format(ref_input(), allele_flip_drop = FALSE,
                      allele_flip_z = FALSE, allele_flip_frq = FALSE)
    ref_expect_dt(res, ref_expected(drop_neither = FALSE, flip_z = FALSE,
                                    flip_frq = FALSE))
})

test_that("bi_allelic_filter = FALSE needs flip_frq_as_biallelic to flip FRQ", {
    expect_error(
        ref_format(ref_input(), bi_allelic_filter = FALSE),
        "only bi-allelic SNPs can be considered"
    )
    res <- ref_format(ref_input(), bi_allelic_filter = FALSE,
                      flip_frq_as_biallelic = TRUE)
    ref_expect_dt(res, ref_expected(drop_multi = FALSE))
})

test_that("on_ref_genome = FALSE and a lower-case ref_genome give the default result", {
    res <- ref_format(ref_input(), on_ref_genome = FALSE,
                      ref_genome = "grch37")
    ref_expect_dt(res, ref_expected())
})

test_that("imputation_ind marks the flipped rows", {
    res <- ref_format(ref_input(), imputation_ind = TRUE)
    expected <- ref_expected()
    expected[, flipped := ifelse(SNP %in% ref_flip_snps, TRUE, NA)]
    ref_expect_dt(res, expected)
})

# Every row's alleles swapped: six rows now carry the reference as A2 and
# five as A1, so a majority vote says the effect is on A1.
ref_swapped <- function(a1 = "A1", a2 = "A2") {
    dt <- ref_input()
    data.table::setnames(dt, c("NEA", "EA"), c(a2, a1))
    data.table::setcolorder(dt, c("SNP", "CHR", "BP", a1, a2))
    dt
}

test_that("infer_eff_direction renames swapped A1/A2 columns before flipping", {
    res <- ref_format(ref_swapped())
    ref_expect_dt(res, ref_expected())
    # switched off, the six rows are flipped one by one instead
    res <- ref_format(ref_swapped(), infer_eff_direction = FALSE)
    ref_expect_dt(res, ref_expected(ref_swapped()))
})

test_that("eff_on_minor_alleles runs the reference vote when inference is off", {
    # NEA/EA names are unambiguous: by default nothing is renamed and the
    # swapped rows are flipped one by one
    swapped <- ref_swapped("NEA", "EA")
    res <- ref_format(swapped)
    data.table::setnames(swapped, c("NEA", "EA"), c("A1", "A2"))
    ref_expect_dt(res, ref_expected(swapped))
    # eff_on_minor_alleles forces the reference vote, which renames
    res <- ref_format(ref_swapped(), infer_eff_direction = FALSE,
                      eff_on_minor_alleles = TRUE)
    ref_expect_dt(res, ref_expected())
    expect_error(
        ref_format(ref_input(), eff_on_minor_alleles = TRUE,
                   on_ref_genome = FALSE),
        "on_ref_genome must equal TRUE to use eff_on_minor_alleles"
    )
})

# A row at 1:10, in the N run at the start of chromosome 1, where dbSNP has
# no SNP. Its values are made up.
ref_empty_row <- function(snp) {
    data.table::data.table(SNP = snp, CHR = 1L, BP = 10L, NEA = "A",
                           EA = "G", FRQ = 0.5, BETA = 0.1, SE = 0.01,
                           Z = 10, P = 0.01)
}

test_that("no dbSNP 155 SNP sits at 1:10", {
    ref_run()
    hits <- BSgenome::snpsByOverlaps(
        SNPlocs.Hsapiens.dbSNP155.GRCh37::SNPlocs.Hsapiens.dbSNP155.GRCh37,
        GenomicRanges::GRanges("1", IRanges::IRanges(10, width = 1)))
    expect_length(hits, 0)
})

test_that("snp_ids_are_rs_ids = FALSE imputes rs IDs from CHR and BP", {
    dt <- ref_input()
    dt[, SNP := paste0("id", seq_len(.N))]
    dt <- rbind(dt, ref_empty_row("id13"))
    log_dir <- file.path(unit_tempdir(), "logs")
    res <- ref_format(dt, snp_ids_are_rs_ids = FALSE, log_folder_ind = TRUE,
                      log_folder = log_dir)
    expected <- ref_expected()
    expected[, ID := paste0("id", match(SNP, ref_oracle$SNP))]
    # the old IDs sit just after the alleles: this placement pins the
    # current output
    data.table::setcolorder(expected, c("SNP", "CHR", "BP", "A1", "A2", "ID"))
    ref_expect_dt(res$sumstats, expected)
    expect_identical(names(res$log_files),
                     c("snp_not_found_from_chr_bp",
                       "alleles_dont_match_ref_gen", "snp_bi_allelic"))
    expect_identical(
        readLines(file.path(log_dir, "snp_not_found_from_chr_bp.tsv.gz")),
        c("ID\tCHR\tBP\tA1\tA2\tFRQ\tBETA\tSE\tZ\tP\tSNP",
          "id13\t1\t10\tA\tG\t0.5\t0.1\t0.01\t10\t0.01\tNA"))
})

test_that("chr:bp and malformed SNP IDs are replaced from the reference", {
    dt <- ref_input()
    dt[SNP == "rs1008078", SNP := "1:91189731"]
    dt[SNP == "rs1043209", SNP := "snp_x"]
    dt <- rbind(dt, ref_empty_row("1:10"))
    log_dir <- file.path(unit_tempdir(), "logs")
    res <- ref_format(dt, log_folder_ind = TRUE, log_folder = log_dir)
    ref_expect_dt(res$sumstats, ref_expected())
    expect_identical(names(res$log_files),
                     c("snp_not_found_from_chr_bp", "snp_multi_colon",
                       "snp_not_found_from_bp_chr",
                       "alleles_dont_match_ref_gen", "snp_bi_allelic"))
    read_log <- function(name) {
        readLines(file.path(log_dir, paste0(name, ".tsv.gz")))
    }
    # snp_x is found from its CHR/BP; no ID has two colons. Both logs are
    # written all the same, with a header and no rows; their column order
    # pins the current output.
    expect_identical(read_log("snp_not_found_from_chr_bp"),
                     "CHR\tBP\tA1\tA2\tFRQ\tBETA\tSE\tZ\tP\tSNP")
    expect_identical(read_log("snp_multi_colon"),
                     "SNP\tCHR\tBP\tA1\tA2\tFRQ\tBETA\tSE\tZ\tP")
    # 1:10 has no SNP: logged with the CHR1/BP1 parsed from its ID
    expect_identical(read_log("snp_not_found_from_bp_chr"), c(
        "CHR\tBP\tA1\tA2\tFRQ\tBETA\tSE\tZ\tP\tCHR1\tBP1\tSNP",
        "1\t10\tA\tG\t0.5\t0.1\t0.01\t10\t0.01\t1\t10\tNA"))
})

test_that("missing CHR and BP are imputed from the SNP ID, unknown IDs logged", {
    dt <- ref_input()
    unknown <- data.table::copy(dt[1])[, SNP := "rs9999999999"]
    dt <- rbind(dt, unknown)[, c("CHR", "BP") := NULL]
    log_dir <- file.path(unit_tempdir(), "logs")
    res <- ref_format(dt, log_folder = log_dir, log_folder_ind = TRUE)
    ref_expect_dt(res$sumstats, ref_expected())
    path <- file.path(log_dir, "chr_bp_not_found_from_snp.tsv.gz")
    expect_identical(res$log_files$chr_bp_not_found_from_snp, path)
    logged <- data.table::fread(path)
    expect_identical(logged$SNP, "rs9999999999")
    # headers are already standardised when the log is written; the column
    # order pins the current output
    expect_identical(names(logged),
                     c("SNP", "A1", "A2", "FRQ", "BETA", "SE", "Z", "P",
                       "CHR", "BP"))
    expect_true(is.na(logged$CHR) && is.na(logged$BP))
})

test_that("missing A1 and A2 are taken from the reference", {
    dt <- ref_input()[, c("NEA", "EA") := NULL]
    res <- ref_format(dt)
    # A1 is the reference base, A2 the alternative; nothing is flipped and
    # the two multi-allelic SNPs are dropped
    expected <- data.table::copy(ref_input())
    expected[, NEA := ref_oracle$ref]
    expected[, EA := ref_oracle$alt]
    expected <- ref_expected(expected)
    # pins the current output: the helper column alt_alleles is kept
    expected[, alt_alleles := A2]
    ref_expect_dt(res, expected)
})

#### Argument validation that reaches the reference packages ####

test_that("dbSNP must be a positive number with its SNPlocs package installed", {
    skip_without_ref37()
    expect_error(unit_format(unit_sumstats(), dbSNP = "155"),
                 "`dbSNP` must be a positive integer", fixed = TRUE)
    expect_error(unit_format(unit_sumstats(), dbSNP = -1),
                 "`dbSNP` must be a positive integer", fixed = TRUE)
    expect_error(
        unit_format(unit_sumstats(), dbSNP = 999),
        "please install the Bioconductor package 'SNPlocs.Hsapiens.dbSNP999.GRCh37'",
        fixed = TRUE)
})

test_that("dbSNP_tarball must exist and be named for the build", {
    skip_without_ref37()
    expect_error(
        unit_format(unit_sumstats(),
                    dbSNP_tarball = file.path(unit_tempdir(), "none.tar.gz")),
        "The dbSNP_tarball parameter is invalid", fixed = TRUE)
    # an empty file is enough: the name is checked before it is opened
    tb <- file.path(unit_tempdir(), "SNPlocs.dbSNP156.GRCh38.tar.gz")
    file.create(tb)
    expect_error(
        unit_format(unit_sumstats(), dbSNP_tarball = tb, on_ref_genome = TRUE),
        "does not appear to be from the specified", fixed = TRUE)
})

test_that("ref_genome must be GRCh37 or GRCh38, and NULL needs both builds", {
    skip_without_ref37()
    expect_error(unit_format(unit_sumstats(), ref_genome = "GRCh36"),
                 "The chosen genome build must be one of GRCh37 or GRCh38",
                 fixed = TRUE)
    skip_if(requireNamespace("SNPlocs.Hsapiens.dbSNP155.GRCh38",
                             quietly = TRUE),
            "GRCh38 SNPlocs installed: inference would run")
    expect_error(
        unit_format(unit_sumstats(), ref_genome = NULL),
        "To use dbSNP=155 on GRCh38, please install the Bioconductor package",
        fixed = TRUE)
})
