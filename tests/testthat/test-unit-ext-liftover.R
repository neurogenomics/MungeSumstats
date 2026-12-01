# Unit tests for liftover(), get_chain_file() and the GRanges helpers.
# Every chain used is a bundled one (inst/extdata), copied to a temp dir.
#
# Expected positions are read off the bundled GRCh37 -> GRCh38 chain:
#   chain 1 1 249250621 + 10000 267719 1 248956422 + 10000 297968 2
#     167417 50000 80249 / 40302
#     -> 10001..177417 map to themselves; 177418..227417 are a gap
#        (no mapping); 227418..267719 map to p + 30249.
#   chain 1 1 249250621 + 317719 471368 1 248956422 - 248454805 248608454 3
#     -> one block on the minus strand: p maps to
#        248956422 - (248454805 + (p - 1 - 317719)) = 819337 - p.
#   chain 1 1 249250621 + 521368 13009210 1 248956422 + 585988 12949384 4
#     first block 1044707 long -> 521369..1566075 map to p + 64620.

ext_chain <- function(f = "GRCh37_to_GRCh38.chain.gz", gunzip = FALSE,
                      env = parent.frame()) {
    d <- unit_tempdir(env = env)
    p <- file.path(d, f)
    stopifnot(file.copy(system.file("extdata", f, package = "MungeSumstats"),
                        p))
    if (gunzip) p <- as.character(R.utils::gunzip(p, remove = FALSE))
    p
}

# five chr1 SNPs, one per case worked out above
ext_lift_input <- function() {
    data.table::data.table(
        SNP = paste0("rs", 1:5),
        CHR = "1",
        BP = c(100000L, 250000L, 200000L, 1000000L, 400000L),
        A1 = c("A", "C", "G", "T", "A"),
        A2 = c("G", "T", "A", "C", "C"),
        BETA = c(0.1, 0.2, 0.3, 0.4, 0.5),
        SE = 0.01,
        P = c(0.01, 0.02, 0.03, 0.04, 0.05)
    )
}

ext_lift <- function(...) {
    suppressMessages(MungeSumstats::liftover(...))
}

test_that("liftover GRCh37 -> GRCh38 gives the hand-worked positions", {
    out <- ext_lift(sumstats_dt = ext_lift_input(),
                    convert_ref_genome = "GRCh38", ref_genome = "GRCh37",
                    local_chain = ext_chain())
    # rs3 (1:200000) sits in the chain gap and is dropped
    expected <- data.table::data.table(
        SNP = c("rs1", "rs2", "rs4", "rs5"),
        CHR = factor(rep("1", 4)), # factor: pins the current output
        BP = c(100000L, 250000L + 30249L, 1000000L + 64620L,
               819337L - 400000L),
        A1 = c("A", "C", "T", "A"),
        A2 = c("G", "T", "C", "C"),
        BETA = c(0.1, 0.2, 0.4, 0.5),
        SE = 0.01,
        P = c(0.01, 0.02, 0.04, 0.05),
        IMPUTATION_gen_build = TRUE
    )
    expect_equal(out, expected)
    expect_identical(names(out), names(expected))
    expect_identical(vapply(out, function(x) class(x)[1], ""),
                     vapply(expected, function(x) class(x)[1], ""))
})

test_that("liftover matches an independent rtracklayer liftOver", {
    chain_txt <- ext_chain(gunzip = TRUE)
    dt <- data.table::data.table(
        SNP = paste0("rs", 1:8),
        CHR = c("1", "1", "1", "2", "2", "X", "22", "1"),
        BP = c(100000L, 250000L, 1000000L, 100821548L, 50000000L,
               50858748L, 30000000L, 400000L),
        A1 = "A", A2 = "G"
    )
    chain <- rtracklayer::import.chain(chain_txt)
    gr <- GenomicRanges::GRanges(
        dt$CHR, IRanges::IRanges(dt$BP, width = 1))
    hits <- rtracklayer::liftOver(gr, chain)
    keep <- S4Vectors::elementNROWS(hits) == 1
    ref <- unlist(hits[keep])
    out <- ext_lift(sumstats_dt = data.table::copy(dt),
                    convert_ref_genome = "GRCh38", ref_genome = "GRCh37",
                    local_chain = chain_txt, imputation_ind = FALSE)
    expect_identical(out$SNP, dt$SNP[keep])
    expect_identical(as.character(out$CHR),
                     as.character(GenomicRanges::seqnames(ref)))
    expect_identical(out$BP, GenomicRanges::start(ref))
    # values recorded in GitHub issue #104 for two of these SNPs
    expect_equal(out[SNP == "rs4"]$BP, 100205086L)
    expect_equal(out[SNP == "rs6"]$BP, 51115913L)
})

test_that("a gzipped and a gunzipped local chain give the same result", {
    gz <- ext_chain()
    txt <- ext_chain(gunzip = TRUE)
    a <- ext_lift(sumstats_dt = ext_lift_input(), convert_ref_genome = "GRCh38",
                  ref_genome = "GRCh37", local_chain = gz)
    b <- ext_lift(sumstats_dt = ext_lift_input(), convert_ref_genome = "GRCh38",
                  ref_genome = "GRCh37", local_chain = txt)
    expect_identical(a, b)
    # the user's gzipped chain is left in place
    expect_true(file.exists(gz))
    expect_identical(list.files(dirname(gz)), basename(gz))
})

test_that("liftover GRCh38 -> GRCh37 inverts the positions", {
    dt <- data.table::data.table(SNP = c("rs1", "rs2", "rs4"), CHR = "1",
                                 BP = c(100000L, 280249L, 1064620L),
                                 A1 = "A", A2 = "G")
    out <- ext_lift(sumstats_dt = dt, convert_ref_genome = "GRCh37",
                    ref_genome = "GRCh38",
                    local_chain = ext_chain("GRCh38_to_GRCh37.chain.gz"),
                    imputation_ind = FALSE)
    expected <- data.table::data.table(
        SNP = c("rs1", "rs2", "rs4"), CHR = factor(rep("1", 3)), # factor: pins the current output
        BP = c(100000L, 250000L, 1000000L), A1 = "A", A2 = "G")
    expect_equal(out, expected)
    expect_identical(vapply(out, function(x) class(x)[1], ""),
                     vapply(expected, function(x) class(x)[1], ""))
})

test_that("liftover messages name the builds and the chain source", {
    msgs <- testthat::capture_messages(MungeSumstats::liftover(
        sumstats_dt = ext_lift_input(), convert_ref_genome = "hg38",
        ref_genome = "hg19", local_chain = ext_chain()))
    expect_true(any(grepl("Performing data liftover from hg19 to hg38",
                          msgs, fixed = TRUE)))
    expect_true(any(grepl("Using local chain file", msgs, fixed = TRUE)))
    expect_false(any(grepl("Downloading", msgs, fixed = TRUE)))
})

test_that("chain_source is case-insensitive and ignored with a local chain", {
    ch <- ext_chain()
    ens <- ext_lift(sumstats_dt = ext_lift_input(),
                    convert_ref_genome = "GRCh38", ref_genome = "GRCh37",
                    local_chain = ch)
    ucsc <- ext_lift(sumstats_dt = ext_lift_input(),
                     convert_ref_genome = "GRCh38", ref_genome = "GRCh37",
                     local_chain = ch, chain_source = "UCSC")
    expect_identical(ucsc, ens)
})

test_that("liftover rejects an invalid chain_source or local_chain", {
    dt <- ext_lift_input()
    expect_error(MungeSumstats::liftover(dt, convert_ref_genome = "GRCh38",
                                         ref_genome = "GRCh37",
                                         chain_source = "ncbi"),
                 "must be one of Ensembl or UCSC")
    expect_error(MungeSumstats::liftover(dt, convert_ref_genome = "GRCh38",
                                         ref_genome = "GRCh37",
                                         chain_source = c("ucsc", "ensembl")),
                 "must be one of Ensembl or UCSC")
    expect_error(MungeSumstats::liftover(dt, convert_ref_genome = "GRCh38",
                                         ref_genome = "GRCh37",
                                         local_chain = tempfile()),
                 "local_chain parameter is invalid")
})

test_that("liftover leaves the data alone when there is nothing to do", {
    dt <- ext_lift_input()
    # no target build
    expect_identical(MungeSumstats::liftover(data.table::copy(dt),
                                             convert_ref_genome = NULL,
                                             ref_genome = "GRCh37"), dt)
    # synonyms of the same build
    expect_identical(MungeSumstats::liftover(data.table::copy(dt),
                                             convert_ref_genome = "GRCh37",
                                             ref_genome = "hg19"), dt)
    # unknown query build: message, no conversion
    expect_message(
        out <- MungeSumstats::liftover(data.table::copy(dt),
                                       convert_ref_genome = "GRCh38",
                                       ref_genome = NULL),
        "Could not recognize genome build of:\n - query_genome")
    expect_identical(out, dt)
})

test_that("liftover as_granges returns lifted GRanges in the chosen style", {
    gr <- ext_lift(sumstats_dt = ext_lift_input(),
                   convert_ref_genome = "GRCh38", ref_genome = "GRCh37",
                   local_chain = ext_chain(), as_granges = TRUE)
    expect_s4_class(gr, "GRanges")
    expect_identical(as.character(GenomicRanges::seqnames(gr)), rep("1", 4))
    expect_identical(GenomicRanges::start(gr),
                     c(100000L, 280249L, 1064620L, 419337L))
    expect_identical(GenomicRanges::width(gr), rep(1L, 4))
    expect_identical(names(GenomicRanges::mcols(gr)),
                     c("SNP", "A1", "A2", "BETA", "SE", "P",
                       "IMPUTATION_gen_build"))
    expect_identical(gr$SNP, c("rs1", "rs2", "rs4", "rs5"))
    expect_true(all(gr$IMPUTATION_gen_build))
    ucsc <- ext_lift(sumstats_dt = ext_lift_input(),
                     convert_ref_genome = "GRCh38", ref_genome = "GRCh37",
                     local_chain = ext_chain(), as_granges = TRUE,
                     style = "UCSC", imputation_ind = FALSE)
    expect_identical(as.character(GenomicRanges::seqnames(ucsc)),
                     rep("chr1", 4))
    expect_false("IMPUTATION_gen_build" %in% names(GenomicRanges::mcols(ucsc)))
})

test_that("liftover keeps a separate end column when end_col is given", {
    dt <- data.table::data.table(SNP = c("rs1", "rs2"), CHR = "1",
                                 BP = c(100000L, 249999L),
                                 END = c(100001L, 250000L),
                                 A1 = "A", A2 = "G")
    out <- ext_lift(sumstats_dt = dt, convert_ref_genome = "GRCh38",
                    ref_genome = "GRCh37", local_chain = ext_chain(),
                    end_col = "END", imputation_ind = FALSE)
    expected <- data.table::data.table(
        SNP = c("rs1", "rs2"), CHR = factor(c("1", "1")), # factor: pins the current output
        BP = c(100000L, 249999L + 30249L),
        A1 = "A", A2 = "G",
        END = c(100001L, 250000L + 30249L))
    expect_equal(out, expected)
    expect_identical(vapply(out, function(x) class(x)[1], ""),
                     vapply(expected, function(x) class(x)[1], ""))
})

test_that("liftover reformats chr prefixes and drops rmv_chr rows", {
    dt <- ext_lift_input()
    dt[, CHR := c("chr1", "chr1", "chr1", "chr1", "chrX")]
    dt[5, BP := 50858748L]
    expect_message(
        out <- MungeSumstats::liftover(dt, convert_ref_genome = "GRCh38",
                                       ref_genome = "GRCh37",
                                       local_chain = ext_chain(),
                                       rmv_chr = "X", imputation_ind = FALSE),
        "1 SNPs are on chromosomes X and will be removed")
    expect_identical(out$SNP, c("rs1", "rs2", "rs4"))
    expect_identical(as.character(out$CHR), rep("1", 3))
    expect_identical(out$BP, c(100000L, 280249L, 1064620L))
})

test_that("get_chain_file reads a cached chain without downloading", {
    txt <- ext_chain(gunzip = TRUE)
    msgs <- testthat::capture_messages(
        ch <- MungeSumstats:::get_chain_file(from = "hg19", to = "hg38",
                                             chain_source = "ensembl",
                                             save_dir = dirname(txt)))
    expect_true(any(grepl("Using existing chain file from ensembl", msgs,
                          fixed = TRUE)))
    expect_s4_class(ch, "Chain")
    expect_identical(sort(names(ch)),
                     sort(names(rtracklayer::import.chain(txt))))
    gr <- GenomicRanges::GRanges("1", IRanges::IRanges(250000, width = 1))
    expect_identical(GenomicRanges::start(unlist(
        rtracklayer::liftOver(gr, ch))), 280249L)
    expect_error(MungeSumstats:::get_chain_file(from = "hg19", to = "hg38",
                                                chain_source = "ncbi"),
                 "should be one of")
})

test_that("get_chain_file downloads the Ensembl chain (network)", {
    skip_on_cran()
    skip_if_offline()
    save_dir <- unit_tempdir()
    ch <- suppressWarnings(suppressMessages(
        MungeSumstats:::get_chain_file(from = "hg38", to = "hg19",
                                       chain_source = "ensembl",
                                       save_dir = save_dir)))
    # either the download or the bundled fallback leaves the gunzipped chain
    expect_identical(list.files(save_dir), "GRCh38_to_GRCh37.chain")
    gr <- GenomicRanges::GRanges("1", IRanges::IRanges(c(100000, 280249),
                                                      width = 1))
    expect_identical(GenomicRanges::start(unlist(
        rtracklayer::liftOver(gr, ch))), c(100000L, 250000L))
})

test_that("granges_style switches between NCBI and UCSC names", {
    gr <- GenomicRanges::GRanges(c("chr1", "chrX"),
                                 IRanges::IRanges(c(10, 20), width = 1))
    ncbi <- MungeSumstats:::granges_style(gr)
    expect_identical(as.character(GenomicRanges::seqnames(ncbi)), c("1", "X"))
    ucsc <- MungeSumstats:::granges_style(ncbi, style = "UCSC")
    expect_identical(as.character(GenomicRanges::seqnames(ucsc)),
                     c("chr1", "chrX"))
    expect_identical(GenomicRanges::start(ucsc), c(10L, 20L))
})

test_that("to_granges and to_vranges carry the sumstats columns", {
    dt <- unit_sumstats()
    expect_message(gr <- MungeSumstats:::to_granges(dt),
                   "Converting summary statistics to GenomicRanges")
    expect_identical(as.character(GenomicRanges::seqnames(gr)),
                     c("1", "1", "2"))
    expect_identical(GenomicRanges::start(gr), c(100L, 200L, 300L))
    expect_identical(GenomicRanges::end(gr), c(100L, 200L, 300L))
    expect_identical(names(GenomicRanges::mcols(gr)),
                     c("SNP", "A1", "A2", "BETA", "SE", "P"))
    expect_identical(gr$BETA, dt$BETA)
    gr_ucsc <- suppressMessages(MungeSumstats:::to_granges(dt, style = "UCSC"))
    expect_identical(as.character(GenomicRanges::seqnames(gr_ucsc)),
                     c("chr1", "chr1", "chr2"))
    vr <- suppressMessages(MungeSumstats:::to_vranges(dt))
    expect_s4_class(vr, "VRanges")
    # A1 is the reference allele, A2 the alternative
    expect_identical(VariantAnnotation::ref(vr), dt$A1)
    expect_identical(as.character(VariantAnnotation::alt(vr)), dt$A2)
    expect_identical(as.character(VariantAnnotation::sampleNames(vr)),
                     rep("GWAS", 3))
    expect_identical(names(GenomicRanges::mcols(vr)),
                     c("SNP", "BETA", "SE", "P"))
})

test_that("granges_to_dt returns chr, start, end and the metadata", {
    gr <- GenomicRanges::GRanges(c("1", "2"),
                                 IRanges::IRanges(c(5L, 7L), c(5L, 9L)))
    expect_identical(MungeSumstats:::granges_to_dt(gr),
                     data.table::data.table(chr = c("1", "2"),
                                            start = c(5L, 7L),
                                            end = c(5L, 9L)))
    gr$SNP <- c("rs1", "rs2")
    # P stored as text is made numeric by check_numeric
    gr$P <- c("0.5", "0.25")
    expect_equal(MungeSumstats:::granges_to_dt(gr),
                 data.table::data.table(chr = c("1", "2"), start = c(5L, 7L),
                                        end = c(5L, 9L), SNP = c("rs1", "rs2"),
                                        P = c(0.5, 0.25)))
    expect_null(MungeSumstats:::granges_to_dt(NULL))
})

# ---- format_sumstats: convert_ref_genome, chain_source, local_chain ----

test_that("format_sumstats rejects bad liftover arguments before the references", {
    # validate_parameters checks these before any reference package
    ss <- unit_sumstats()
    sp <- tempfile(fileext = ".tsv.gz")
    expect_error(MungeSumstats::format_sumstats(
        ss, ref_genome = "GRCh37", convert_ref_genome = "GRCh36",
        save_path = sp),
        "genome build to convert to must be one of")
    expect_error(MungeSumstats::format_sumstats(
        ss, ref_genome = "GRCh37", convert_ref_genome = "GRCh38",
        chain_source = "ncbi", save_path = sp),
        "must be one of Ensembl or UCSC")
    expect_error(MungeSumstats::format_sumstats(
        ss, ref_genome = "GRCh37", convert_ref_genome = "GRCh38",
        local_chain = tempfile(), save_path = sp),
        "local_chain parameter is invalid")
    expect_false(file.exists(sp))
})

test_that("format_sumstats lifts GRCh37 to GRCh38 with a local chain", {
    skip_without_ref37()
    ss <- unit_sumstats(CHR = c("1", "1", "1"),
                        BP = c(250000L, 1000000L, 200000L))
    gz <- ext_chain()
    txt <- ext_chain(gunzip = TRUE)
    sp <- file.path(unit_tempdir(), "lift.tsv.gz")
    out <- unit_format(data.table::copy(ss), convert_ref_genome = "GRCh38", local_chain = gz,
                       save_path = sp)
    # rs3 falls in the chain gap; the rest are sorted by the new BP
    expected <- data.table::data.table(
        SNP = c("rs1", "rs2"), CHR = c("1", "1"),
        BP = c(280249L, 1064620L), A1 = c("A", "C"), A2 = c("G", "T"),
        BETA = c(0.1, -0.2), SE = c(0.01, 0.02), P = c(0.01, 0.02))
    expect_equal(out, expected, ignore_attr = "sorted")
    expect_identical(names(out), names(expected))
    expect_identical(vapply(out, class, ""), vapply(expected, class, ""))
    expect_identical(readLines(sp), c(
        "SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP",
        "rs1\t1\t280249\tA\tG\t0.1\t0.01\t0.01",
        "rs2\t1\t1064620\tC\tT\t-0.2\t0.02\t0.02"))
    # gunzipped chain, imputation flag and UCSC chain_source (ignored with a
    # local chain) give the same rows
    out2 <- unit_format(data.table::copy(ss), convert_ref_genome = "GRCh38", local_chain = txt,
                        chain_source = "ucsc", imputation_ind = TRUE)
    expect_equal(out2, data.table::copy(expected)[, IMPUTATION_gen_build :=
                                                       TRUE],
                 ignore_attr = "sorted")
    # same build: no liftover
    out3 <- unit_format(data.table::copy(ss), convert_ref_genome = "GRCh37")
    expect_identical(out3$BP, c(200000L, 250000L, 1000000L))
})

test_that("format_sumstats lifts GRCh38 to GRCh37 (GRCh38 references)", {
    skip_if_not_installed("SNPlocs.Hsapiens.dbSNP155.GRCh38")
    skip_if_not_installed("BSgenome.Hsapiens.NCBI.GRCh38")
    ss <- unit_sumstats(CHR = c("1", "1", "1"),
                        BP = c(280249L, 1064620L, 100000L))
    out <- unit_format(data.table::copy(ss), ref_genome = "GRCh38", convert_ref_genome = "GRCh37",
                       local_chain = ext_chain("GRCh38_to_GRCh37.chain.gz"))
    expect_identical(out$SNP, c("rs3", "rs1", "rs2"))
    expect_identical(out$BP, c(100000L, 250000L, 1000000L))
})
