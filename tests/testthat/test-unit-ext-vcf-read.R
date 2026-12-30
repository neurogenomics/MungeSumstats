# Unit tests for reading VCF input: read_vcf, read_vcf_parallel, vcf2df,
# select_vcf_fields, index_vcf, is_tabix, get_vcf_sample_ids,
# read_vcf_genome, read_vcf_info, read_vcf_markername, check_vcf.
# read_vcf() and index_vcf() write .bgz/.tbi next to their input, so every
# test reads a copy in its own temp dir.

ext_als_copy <- function(name = "ALSvcf.vcf", dest = name, edit = NULL,
                         env = parent.frame()) {
    d <- unit_tempdir(env = env)
    p <- file.path(d, dest)
    src <- system.file("extdata", name, package = "MungeSumstats")
    if (is.null(edit)) {
        stopifnot(file.copy(src, p))
    } else {
        writeLines(edit(readLines(src)), p)
    }
    p
}

# The expected read_vcf() table, built from the VCF text alone: the data
# lines deduplicated (ALSvcf.vcf repeats most lines), INFO AF and the
# FORMAT fields parsed by name, P = 10^-LP.
ext_als_expected <- function() {
    l <- readLines(system.file("extdata", "ALSvcf.vcf",
                               package = "MungeSumstats"))
    body <- unique(l[!startsWith(l, "#")])
    f <- strsplit(body, "\t", fixed = TRUE)
    field <- function(i) vapply(f, `[`, "", i)
    fmt <- function(key) {
        vapply(f, function(x) {
            keys <- strsplit(x[9], ":", fixed = TRUE)[[1]]
            vals <- strsplit(x[10], ":", fixed = TRUE)[[1]]
            as.numeric(vals[keys == key])
        }, numeric(1))
    }
    lp <- fmt("LP")
    data.table::data.table(
        SNP = field(3),
        chr = field(1),
        BP = as.integer(field(2)),
        # end = POS + nchar(REF) - 1, so indels span more than one base
        end = as.integer(field(2)) + nchar(field(4)) - 1L,
        REF = field(4),
        ALT = field(5),
        FILTER = field(7),
        AF = as.numeric(sub("^AF=", "", field(8))),
        # geno fields come in header order (AF ES ID LP SE ...); geno AF
        # duplicates INFO AF and geno ID duplicates the ID column, so both go
        ES = fmt("ES"),
        LP = lp,
        SE = fmt("SE"),
        P = 10^(-lp)
    )
}

test_that("ALSvcf fixture holds 415 lines of 101 distinct variants", {
    expected <- ext_als_expected()
    expect_identical(nrow(expected), 101L)
    expect_identical(sum(!startsWith(readLines(system.file(
        "extdata", "ALSvcf.vcf", package = "MungeSumstats")), "#")), 415L)
})

test_that("read_vcf returns the deduplicated variants with P from LP", {
    p <- ext_als_copy()
    msgs <- testthat::capture_messages(
        out <- MungeSumstats::read_vcf(path = p, nThread = 1))
    expect_equal(out, ext_als_expected(), tolerance = 1e-12)
    expect_identical(names(out), names(ext_als_expected()))
    expect_identical(vapply(out, class, ""),
                     c(SNP = "character", chr = "character", BP = "integer",
                       end = "integer", REF = "character", ALT = "character",
                       FILTER = "character", AF = "numeric", ES = "numeric",
                       LP = "numeric", SE = "numeric", P = "numeric"))
    expect_true(any(grepl("Dropped 314 duplicate rows", msgs, fixed = TRUE)))
    expect_true(any(grepl("Renaming ID as SNP", msgs, fixed = TRUE)))
    expect_true(any(grepl("No INFO (SI) column detected", msgs,
                          fixed = TRUE)))
    # the plain VCF is bgzipped and indexed beside the input
    expect_identical(sort(list.files(dirname(p))),
                     c("ALSvcf.vcf", "ALSvcf.vcf.bgz", "ALSvcf.vcf.bgz.tbi"))
})

test_that("read_vcf reads a gzipped (not bgzipped) VCF the same way", {
    p <- ext_als_copy("ALSvcf.vcf.gz")
    out <- suppressMessages(MungeSumstats::read_vcf(path = p))
    expect_equal(out, ext_als_expected(), tolerance = 1e-12)
    # index_vcf gunzips the .gz in place, then bgzips and indexes it
    expect_identical(sort(list.files(dirname(p))),
                     c("ALSvcf.vcf", "ALSvcf.vcf.bgz", "ALSvcf.vcf.bgz.tbi"))
})

test_that("read_vcf without params gives the same table", {
    p <- ext_als_copy()
    out <- suppressMessages(MungeSumstats::read_vcf(path = p,
                                                    use_params = FALSE))
    expect_equal(out, ext_als_expected(), tolerance = 1e-12)
    # no index is made when no param is used
    expect_identical(list.files(dirname(p)), "ALSvcf.vcf")
})

test_that("read_vcf with two threads matches the single-threaded table", {
    p <- ext_als_copy()
    out <- suppressMessages(MungeSumstats::read_vcf(path = p, nThread = 2))
    on.exit(suppressMessages(MungeSumstats:::register_cores(
        workers = 1, progressbar = FALSE)), add = TRUE)
    expect_equal(out, ext_als_expected(), tolerance = 1e-12)
})

test_that("read_vcf writes the table to save_path as text", {
    p <- ext_als_copy()
    sp <- file.path(dirname(p), "out.tsv")
    # read_vcf() passes log_folder = "NULL" to check_save_path(), which
    # creates ./NULL; run from the temp dir so it lands there
    withr::local_dir(dirname(p))
    out <- suppressMessages(MungeSumstats::read_vcf(path = p,
                                                    save_path = sp))
    written <- data.table::fread(sp, sep = "\t", nThread = 1,
                                 colClasses = list(character = "chr"))
    expect_equal(written, ext_als_expected(), tolerance = 1e-6)
})

test_that("read_vcf as_datatable = FALSE returns a VCF and can write it", {
    p <- ext_als_copy()
    sp <- file.path(dirname(p), "out.vcf")
    withr::local_dir(dirname(p)) # read_vcf() creates ./NULL, see above
    vcf <- suppressMessages(MungeSumstats::read_vcf(
        path = p, as_datatable = FALSE, save_path = sp))
    expect_s4_class(vcf, "VCF")
    # readVcf keeps the 415 records; no deduplication without the table
    expect_identical(nrow(vcf), 415L)
    expect_identical(VariantAnnotation::samples(VariantAnnotation::header(vcf)),
                     "EBI-a-GCST005647")
    # check_save_path turns a VCF save_path into .vcf.bgz
    out_path <- file.path(dirname(p), "out.vcf.bgz")
    expect_true(file.exists(out_path))
    back <- VariantAnnotation::readVcf(out_path)
    expect_identical(nrow(back), 415L)
    expect_identical(rownames(back), rownames(vcf))
})

test_that("vcf2df flattens INFO and FORMAT fields with sample names", {
    vcf <- VariantAnnotation::readVcf(system.file(
        "extdata", "ALSvcf.vcf", package = "MungeSumstats"))
    out <- suppressMessages(MungeSumstats::vcf2df(vcf))
    e <- ext_als_expected()
    s <- "EBI-a-GCST005647"
    expected <- data.table::data.table(
        ID = e$SNP, chr = e$chr, start = e$BP, end = e$end, REF = e$REF,
        ALT = e$ALT, FILTER = e$FILTER, AF = e$AF)
    expected[, (paste0("AF_", s)) := e$AF]
    expected[, (paste0("ES_", s)) := e$ES]
    expected[, (paste0("LP_", s)) := e$LP]
    expected[, (paste0("SE_", s)) := e$SE]
    expect_equal(out, expected, tolerance = 1e-12)
    # without deduplication every record is kept
    all_rows <- suppressMessages(MungeSumstats::vcf2df(vcf,
                                                       unique_rows = FALSE))
    expect_identical(nrow(all_rows), 415L)
    expect_identical(names(all_rows), names(expected))
    # without sample names the FORMAT columns keep their bare names, so geno
    # AF duplicates INFO AF and is dropped
    bare <- suppressMessages(MungeSumstats::vcf2df(vcf,
                                                   add_sample_names = FALSE))
    expect_identical(names(bare), c("ID", "chr", "start", "end", "REF", "ALT",
                                    "FILTER", "AF", "ES", "LP", "SE"))
    no_ranges <- suppressMessages(MungeSumstats::vcf2df(
        vcf, add_sample_names = FALSE, add_rowranges = FALSE))
    expect_identical(names(no_ranges), c("ID", "AF", "ES", "LP", "SE"))
})

test_that("select_vcf_fields keeps only non-empty fields and one sample", {
    p <- ext_als_copy()
    idx <- suppressMessages(MungeSumstats:::index_vcf(p))
    param <- suppressMessages(MungeSumstats:::select_vcf_fields(
        path = idx, sampled_rows = 100L, samples = 1))
    expect_s4_class(param, "ScanVcfParam")
    expect_identical(VariantAnnotation::vcfInfo(param), "AF")
    expect_identical(VariantAnnotation::vcfGeno(param),
                     c("AF", "ES", "ID", "LP", "SE"))
    expect_identical(VariantAnnotation::vcfSamples(param), "EBI-a-GCST005647")
    expect_length(VariantAnnotation::vcfWhich(param), 0)
    # a sample name that is not in the file selects none
    none <- suppressMessages(MungeSumstats:::select_vcf_fields(
        path = idx, sampled_rows = 100L, samples = "other"))
    expect_identical(VariantAnnotation::vcfSamples(none), character(0))
    # sample names match case-insensitively
    lower <- suppressMessages(MungeSumstats:::select_vcf_fields(
        path = idx, sampled_rows = 100L, samples = "ebi-a-gcst005647"))
    expect_identical(VariantAnnotation::vcfSamples(lower), "EBI-a-GCST005647")
    which <- GenomicRanges::GRanges("1", IRanges::IRanges(10000, 60000))
    w <- suppressMessages(MungeSumstats:::select_vcf_fields(
        path = idx, sampled_rows = 100L, which = which))
    expect_identical(as.character(names(VariantAnnotation::vcfWhich(w))), "1")
})

test_that("read_vcf with which reads only that region", {
    p <- ext_als_copy()
    which <- GenomicRanges::GRanges("1", IRanges::IRanges(10000, 52000))
    out <- suppressMessages(MungeSumstats::read_vcf(path = p, which = which))
    e <- ext_als_expected()
    expect_equal(out, e[BP >= 10000 & BP <= 52000], tolerance = 1e-12)
    expect_identical(out$SNP, c("rs58108140", "rs806731", "rs116400033"))
})

test_that("index_vcf and is_tabix", {
    p <- ext_als_copy()
    expect_identical(MungeSumstats:::is_tabix(p), FALSE)
    expect_message(idx <- MungeSumstats:::index_vcf(p),
                   "bgzip-compressing VCF file")
    expect_identical(idx, paste0(p, ".bgz"))
    expect_true(file.exists(paste0(idx, ".tbi")))
    expect_identical(MungeSumstats:::is_tabix(c(p, idx, tempfile())),
                     c(FALSE, TRUE, FALSE))
    # an indexed file is returned as it is
    expect_message(again <- MungeSumstats:::index_vcf(idx),
                   "File already tabix-indexed")
    expect_identical(again, idx)
    # the index answers a region query
    tbx <- Rsamtools::TabixFile(idx)
    hits <- Rsamtools::scanTabix(
        tbx, param = GenomicRanges::GRanges("1",
                                            IRanges::IRanges(30000, 52000)))
    pos <- unique(vapply(strsplit(hits[[1]], "\t"), `[`, "", 2))
    expect_identical(pos, c("30923", "51479"))
    # a remote path is passed through untouched
    url <- "https://example.org/x.vcf.gz"
    expect_message(remote <- MungeSumstats:::index_vcf(url),
                   "File inferred to be remote")
    expect_identical(remote, url)
    # an empty file with an index is not usable
    empty <- file.path(dirname(p), "empty.vcf.gz")
    file.create(empty)
    file.create(paste0(empty, ".tbi"))
    expect_false(MungeSumstats:::is_tabix(empty))
})

test_that("get_vcf_sample_ids reads the sample column name", {
    expect_identical(MungeSumstats:::get_vcf_sample_ids(ext_als_copy()),
                     "EBI-a-GCST005647")
    # without FORMAT and sample columns there is no sample
    sites <- ext_als_copy(edit = function(l) {
        l <- l[!startsWith(l, "##SAMPLE")]
        vapply(strsplit(l, "\t", fixed = TRUE),
               function(x) paste(x[seq_len(min(8, length(x)))],
                                 collapse = "\t"), "")
    })
    expect_message(ids <- MungeSumstats:::get_vcf_sample_ids(sites),
                   "No ##SAMPLE row found")
    expect_null(ids)
})

test_that("read_vcf_genome falls back to the default build", {
    expect_message(g <- MungeSumstats:::read_vcf_genome(header = NULL),
                   "Defaulting to: HG19/GRCh37")
    expect_identical(g, "HG19/GRCh37")
    expect_identical(MungeSumstats:::read_vcf_genome(
        header = NULL, default_genome = "GRCh38", verbose = FALSE), "GRCh38")
    # ALSvcf contig lines carry no assembly
    h <- VariantAnnotation::scanVcfHeader(ext_als_copy())
    expect_identical(MungeSumstats:::read_vcf_genome(header = h),
                     NA_character_)
})

test_that("read_vcf_info renames SI and makes INFO numeric", {
    dt <- data.table::data.table(SNP = c("rs1", "rs2", "rs3"),
                                 SI = c("0.9", ".", "0.5"))
    expect_message(MungeSumstats:::read_vcf_info(dt), "Renaming SI column")
    expect_identical(dt, data.table::data.table(SNP = c("rs1", "rs2", "rs3"),
                                                INFO = c(0.9, 0, 0.5)))
    # INFO wins over SI: SI is left as it is
    dt2 <- data.table::data.table(INFO = c("1", "."), SI = c("0.2", "0.3"))
    suppressMessages(MungeSumstats:::read_vcf_info(dt2))
    expect_identical(dt2, data.table::data.table(INFO = c(1, 0),
                                                 SI = c("0.2", "0.3")))
    dt3 <- data.table::data.table(SNP = "rs1")
    expect_message(MungeSumstats:::read_vcf_info(dt3),
                   "No INFO \\(SI\\) column detected")
    expect_identical(dt3, data.table::data.table(SNP = "rs1"))
})

test_that("read_vcf_markername renames MarkerName or ID to SNP", {
    dt <- data.table::data.table(ID = "id1", MarkerName = "rs1")
    expect_message(MungeSumstats:::read_vcf_markername(dt),
                   "Renaming MarkerName as SNP")
    expect_identical(names(dt), c("ID", "SNP"))
    dt <- data.table::data.table(ID = "rs1", P = 0.1)
    expect_message(MungeSumstats:::read_vcf_markername(dt),
                   "Renaming ID as SNP")
    expect_identical(names(dt), c("SNP", "P"))
    dt <- data.table::data.table(SNP = "rs1", ID = "x")
    MungeSumstats:::read_vcf_markername(dt)
    expect_identical(names(dt), c("SNP", "ID"))
})

test_that("check_vcf recognises a VCF header", {
    expect_message(
        res <- MungeSumstats:::check_vcf(list("##fileformat=VCFv4.2")),
        "VCF format detected")
    expect_true(res)
    expect_false(MungeSumstats:::check_vcf(list("SNP\tCHR\tBP")))
    h <- VariantAnnotation::scanVcfHeader(ext_als_copy())
    expect_true(MungeSumstats:::check_vcf(h))
})

test_that("unlist_dt unlists list columns in place", {
    dt <- data.table::data.table(a = 1:2)
    dt[, b := list(list("x", "y"))]
    expect_message(MungeSumstats:::unlist_dt(dt), "Unlisting 1 columns")
    expect_identical(dt, data.table::data.table(a = 1:2, b = c("x", "y")))
    plain <- data.table::data.table(a = 1:2)
    expect_silent(res <- MungeSumstats:::unlist_dt(plain))
    expect_null(res)
    expect_identical(plain, data.table::data.table(a = 1:2))
})

# ---- format_sumstats with a VCF path ----

test_that("format_sumstats reads ALSvcf.vcf and ALSvcf.vcf.gz", {
    skip_without_ref37()
    e <- ext_als_expected()
    # standardise_header maps chr -> CHR, REF -> A1, ALT -> A2, AF -> FRQ,
    # ES -> BETA and end -> END; check_col_order moves A1/A2 to 4 and 5
    expected <- data.table::data.table(
        SNP = e$SNP, CHR = e$chr, BP = e$BP, A1 = e$REF, A2 = e$ALT,
        END = e$end, FILTER = e$FILTER, FRQ = e$AF, BETA = e$ES, LP = e$LP,
        SE = e$SE, P = e$P)
    # read_sumstats keys the table on SNP, and the coordinate sort is stable,
    # so rows at the same BP (rs201888535/rs61158452 at 63735 and
    # rs201432136/rs76497350 at 109107) end up in SNP order
    data.table::setorder(expected, BP, SNP)
    for (f in c("ALSvcf.vcf", "ALSvcf.vcf.gz")) {
        p <- ext_als_copy(f)
        sp <- file.path(dirname(p), "out.tsv.gz")
        out <- unit_format(p, save_path = sp)
        expect_equal(out, expected, tolerance = 1e-12, ignore_attr = "sorted",
                     label = f)
        expect_identical(names(out), names(expected))
        expect_identical(vapply(out, class, ""), vapply(expected, class, ""))
        written <- data.table::fread(sp, nThread = 1,
                                     colClasses = list(character = "CHR"))
        expect_equal(written, expected, tolerance = 1e-6, label = f)
    }
})
