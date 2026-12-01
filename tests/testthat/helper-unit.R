# Shared helpers for the test-unit-*.R files.
# testthat sources helper-*.R before the tests, under test_check and
# test_local alike. Nothing here reads a file outside the package.

#' Skip unless the GRCh37 reference packages used by the unit tests are
#' installed: dbSNP 155 SNP locations and the hs37d5 genome.
skip_without_ref37 <- function() {
    testthat::skip_if_not_installed("SNPlocs.Hsapiens.dbSNP155.GRCh37")
    testthat::skip_if_not_installed("BSgenome.Hsapiens.1000genomes.hs37d5")
}

#' A fresh, empty directory under tempdir(), removed when the calling test
#' ends.
unit_tempdir <- function(env = parent.frame()) {
    d <- tempfile("mss_unit_")
    dir.create(d)
    withr::defer(unlink(d, recursive = TRUE), envir = env)
    d
}

#' A copy of the testdata-unit/io/three.vcf fixture in a fresh temp dir.
#' read_vcf() bgzips and indexes a VCF beside its input, so a test that
#' reads the fixture in place would write into the repository.
unit_vcf_copy <- function(env = parent.frame()) {
    p <- file.path(unit_tempdir(env), "three.vcf")
    stopifnot(file.copy(testthat::test_path("testdata-unit", "io",
                                            "three.vcf"), p))
    p
}

#' A small sumstats table. Each argument is a column; NULL drops it.
unit_sumstats <- function(SNP = c("rs1", "rs2", "rs3"),
                          CHR = c("1", "1", "2"),
                          BP = c(100L, 200L, 300L),
                          A1 = c("A", "C", "G"),
                          A2 = c("G", "T", "A"),
                          BETA = c(0.1, -0.2, 0.3),
                          SE = c(0.01, 0.02, 0.03),
                          P = c(0.01, 0.02, 0.03),
                          ...) {
    cols <- c(list(SNP = SNP, CHR = CHR, BP = BP, A1 = A1, A2 = A2,
                   BETA = BETA, SE = SE, P = P), list(...))
    cols <- cols[!vapply(cols, is.null, logical(1))]
    data.table::as.data.table(cols)
}

#' format_sumstats with every step that needs a reference genome switched
#' off, quietly. `ref_genome = "GRCh37"` stops the build being inferred,
#' which would load SNPlocs. Each argument can be overridden through `...`.
#' Returns what format_sumstats returns.
#' validate_parameters() stops when the GRCh37 reference packages are
#' missing, even with every reference step off, so this skips without them.
unit_format <- function(path, ..., quiet = TRUE) {
    skip_without_ref37()
    defaults <- list(
        ref_genome = "GRCh37",
        on_ref_genome = FALSE,
        infer_eff_direction = FALSE,
        strand_ambig_filter = FALSE,
        bi_allelic_filter = FALSE,
        allele_flip_check = FALSE,
        sort_coordinates = TRUE,
        return_data = TRUE,
        nThread = 1L
    )
    # Not modifyList(), which drops an argument passed as NULL
    # (rmv_chr = NULL, drop_na_cols = NULL); keep NULL as a value.
    args <- defaults
    extra <- list(...)
    for (nm in names(extra)) args[nm] <- list(extra[[nm]])
    if (is.null(args$save_path)) {
        args$save_path <- tempfile(fileext = ".tsv.gz")
    }
    args$path <- path
    if (quiet) {
        suppressMessages(suppressWarnings(
            do.call(MungeSumstats::format_sumstats, args)))
    } else {
        do.call(MungeSumstats::format_sumstats, args)
    }
}
