# Unit tests for validate_parameters: the error for each invalid value of
# each format_sumstats argument it checks.
#
# The calls use dbSNP = 156 with a dbSNP_tarball that exists, so the
# SNPlocs packages are never asked for; only the hs37d5 genome is needed
# (ref_genome = "GRCh37").

io_valid_args <- function() {
    list(
        path = unit_sumstats(),
        ref_genome = "GRCh37",
        convert_ref_genome = NULL,
        convert_small_p = TRUE,
        es_is_beta = TRUE,
        compute_z = FALSE,
        compute_n = 0L,
        convert_n_int = TRUE,
        analysis_trait = NULL,
        INFO_filter = 0.9,
        FRQ_filter = 0,
        pos_se = TRUE,
        effect_columns_nonzero = FALSE,
        N_std = 5,
        N_dropNA = TRUE,
        chr_style = "Ensembl",
        rmv_chr = c("X", "Y", "MT"),
        on_ref_genome = TRUE,
        infer_eff_direction = TRUE,
        eff_on_minor_alleles = FALSE,
        strand_ambig_filter = FALSE,
        allele_flip_check = TRUE,
        allele_flip_drop = TRUE,
        allele_flip_z = TRUE,
        allele_flip_frq = TRUE,
        bi_allelic_filter = TRUE,
        flip_frq_as_biallelic = FALSE,
        snp_ids_are_rs_ids = TRUE,
        remove_multi_rs_snp = FALSE,
        frq_is_maf = TRUE,
        indels = TRUE,
        drop_indels = FALSE,
        check_dups = TRUE,
        dbSNP = 156,
        dbSNP_tarball = testthat::test_path("testdata-unit", "io",
                                            "three.vcf"),
        write_vcf = FALSE,
        return_format = "data.table",
        ldsc_format = FALSE,
        save_format = NULL,
        imputation_ind = FALSE,
        log_folder_ind = FALSE,
        log_mungesumstats_msgs = FALSE,
        mapping_file = MungeSumstats:::sumstatsColHeaders,
        tabix_index = FALSE,
        chain_source = "ensembl",
        local_chain = NULL,
        drop_na_cols = c("SNP", "CHR", "BP", "A1", "A2", "FRQ", "BETA", "Z",
                         "OR", "LOG_ODDS", "SIGNED_SUMSTAT", "SE", "P", "N"),
        rmv_chrPrefix = NULL
    )
}

io_validate <- function(...) {
    args <- io_valid_args()
    dots <- list(...)
    # Replace whole values (modifyList would merge data frames column-wise).
    for (nm in names(dots)) args[nm] <- list(dots[[nm]])
    do.call(MungeSumstats:::validate_parameters, args)
}

test_that("validate_parameters accepts the default arguments", {
    skip_if_not_installed("BSgenome.Hsapiens.1000genomes.hs37d5")
    expect_null(io_validate())
    # Values that are allowed besides the defaults.
    expect_null(io_validate(compute_z = "beta"))
    expect_null(io_validate(compute_z = "P"))
    expect_null(io_validate(compute_n = c("ldsc", "GIANT")))
    expect_null(io_validate(compute_n = 1000))
    expect_null(io_validate(rmv_chr = NULL))
    expect_null(io_validate(drop_na_cols = NULL))
    expect_null(io_validate(save_format = "LDSC"))
    expect_null(io_validate(save_format = "opengwas", write_vcf = TRUE))
    expect_null(io_validate(chain_source = "UCSC"))
    expect_null(io_validate(ref_genome = "grch37"))
    for (rf in c("vr", "VRanges", "gr", "GRanges", "GenomicRanges")) {
        expect_null(io_validate(return_format = rf), info = rf)
    }
    for (cs in c("NCBI", "UCSC", "dbSNP", "Ensembl")) {
        expect_null(io_validate(chr_style = cs), info = cs)
    }
})

test_that("validate_parameters checks path, builds, chain and dbSNP first", {
    # These checks come before any package is looked for.
    expect_error(io_validate(path = file.path(tempdir(), "none.tsv")),
                 "Path to GWAS sumstats is not valid")
    expect_error(io_validate(ref_genome = "hg19"),
                 "The chosen genome build must be one of GRCh37 or GRCh38")
    expect_error(io_validate(convert_ref_genome = "hg38"),
                 "The chosen genome build to convert to must be one of")
    expect_error(io_validate(chain_source = "ncbi"),
                 "chain file source to convert to must be one of")
    expect_error(io_validate(chain_source = c("ucsc", "ensembl")),
                 "chain file source to convert to must be one of")
    expect_error(io_validate(local_chain = file.path(tempdir(), "x.chain")),
                 "The local_chain parameter is invalid")
    expect_error(io_validate(dbSNP_tarball = file.path(tempdir(), "x.tar")),
                 "The dbSNP_tarball parameter is invalid")
    expect_error(io_validate(dbSNP_tarball = NULL, dbSNP = 0),
                 "`dbSNP` must be a positive integer")
    expect_error(io_validate(dbSNP_tarball = NULL, dbSNP = "155"),
                 "`dbSNP` must be a positive integer")
})

test_that("validate_parameters asks for a missing SNPlocs package", {
    skip_if(requireNamespace("SNPlocs.Hsapiens.dbSNP144.GRCh37",
                             quietly = TRUE))
    expect_error(io_validate(dbSNP_tarball = NULL, dbSNP = 144),
                 "please install the Bioconductor package 'SNPlocs.Hsapiens.dbSNP144.GRCh37'")
})

test_that("validate_parameters rejects a non-logical value for each flag", {
    skip_if_not_installed("BSgenome.Hsapiens.1000genomes.hs37d5")
    flags <- c("N_dropNA", "convert_small_p", "es_is_beta", "convert_n_int",
               "on_ref_genome", "infer_eff_direction", "eff_on_minor_alleles",
               "strand_ambig_filter", "allele_flip_check", "allele_flip_drop",
               "allele_flip_z", "allele_flip_frq", "bi_allelic_filter",
               "flip_frq_as_biallelic", "snp_ids_are_rs_ids",
               "remove_multi_rs_snp", "frq_is_maf", "indels", "drop_indels",
               "check_dups", "write_vcf", "pos_se", "effect_columns_nonzero",
               "imputation_ind", "log_folder_ind", "log_mungesumstats_msgs")
    for (flag in flags) {
        args <- stats::setNames(list("yes"), flag)
        expect_error(do.call(io_validate, args),
                     paste0("^", flag, " must be either TRUE or FALSE$"),
                     info = flag)
    }
    expect_error(io_validate(compute_z = "SE"),
                 "compute_z must be either TRUE or FALSE")
})

test_that("validate_parameters rejects bad numbers", {
    skip_if_not_installed("BSgenome.Hsapiens.1000genomes.hs37d5")
    expect_error(io_validate(INFO_filter = "0.9"), "INFO_filter must be numeric")
    expect_error(io_validate(FRQ_filter = "0"), "FRQ_filter must be numeric")
    expect_error(io_validate(N_std = "5"), "N_std must be numeric")
    expect_error(io_validate(compute_n = c(10, 20)),
                 "Multiple integer values for compute_n not supported")
    expect_error(io_validate(compute_n = -1),
                 "compute_n must be 0 or an integer value")
    expect_error(io_validate(compute_n = TRUE),
                 "compute_n must be 0 or an integer value")
    expect_error(io_validate(compute_n = c("ldsc", "mean")),
                 "Valid methods to compute N are: ldsc, giant, metal, sum")
})

test_that("validate_parameters rejects bad choices", {
    skip_if_not_installed("BSgenome.Hsapiens.1000genomes.hs37d5")
    expect_error(io_validate(chr_style = "chr"),
                 "chr_style must be one of NCBI, UCSC, dbSNP, Ensembl")
    expect_error(io_validate(rmv_chr = c("X", "23")),
                 "rmv_chr choices must be one or more of")
    expect_error(io_validate(return_format = "tibble"),
                 "MungeSumstats can only output as data.table, GRanges or VRanges objects, not tibble")
    expect_error(io_validate(save_format = "plink"),
                 "save_format must be NULL or one of LDSC or openGWAS")
    expect_error(io_validate(save_format = "openGWAS"),
                 "IEU OpenGWAS format only available when saving as VCF")
    expect_error(io_validate(ldsc_format = TRUE),
                 "`ldsc_format` has been deprecated. Use `save_format='LDSC'`")
    expect_error(io_validate(rmv_chrPrefix = TRUE),
                 "The parameter rmv_chrPrefix is now deprecated")
    expect_error(io_validate(drop_na_cols = 1),
                 "Parameter `drop_na_cols` should be either a character vector")
})

test_that("validate_parameters checks the mapping file shape and content", {
    skip_if_not_installed("BSgenome.Hsapiens.1000genomes.hs37d5")
    map <- MungeSumstats:::sumstatsColHeaders
    msg <- "User supplied mapping file should be a 2 column dataframe"
    expect_error(io_validate(mapping_file = as.matrix(map)), msg)
    expect_error(io_validate(mapping_file = cbind(map, x = 1)), msg)
    bad_names <- map
    names(bad_names) <- c("From", "To")
    expect_error(io_validate(mapping_file = bad_names), msg)
    for (col in c("SNP", "CHR", "BP", "P", "A1", "A2")) {
        expect_error(io_validate(mapping_file = map[map$Corrected != col, ]),
                     msg, info = col)
    }
    unsigned <- map[!map$Corrected %in% c("Z", "OR", "BETA", "LOG_ODDS",
                                          "SIGNED_SUMSTAT"), ]
    expect_error(io_validate(mapping_file = unsigned), msg)
    # Column names are matched whatever their case.
    lower <- map
    names(lower) <- tolower(names(lower))
    expect_null(io_validate(mapping_file = lower))
})
