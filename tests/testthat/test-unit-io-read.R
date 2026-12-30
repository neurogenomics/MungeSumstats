# Unit tests for reading input: read_sumstats, read_header, check_tabular,
# check_vcf, check_numeric, check_empty_cols, remove_empty_cols, DF_to_dt
# and read_log_pval. None of these needs a reference package.

io_tsv_lines <- c(
    "SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP",
    "rs1\t1\t100\tA\tG\t0.1\t0.01\t0.01",
    "rs2\t1\t200\tC\tT\t-0.2\t0.02\t0.02",
    "rs3\t2\t300\tG\tA\t0.3\t0.03\t0.03"
)

# The table fread makes of io_tsv_lines: CHR and BP come back as integers.
io_read_expected <- function() {
    data.table::data.table(
        SNP = c("rs1", "rs2", "rs3"),
        CHR = c(1L, 1L, 2L),
        BP = c(100L, 200L, 300L),
        A1 = c("A", "C", "G"),
        A2 = c("G", "T", "A"),
        BETA = c(0.1, -0.2, 0.3),
        SE = c(0.01, 0.02, 0.03),
        P = c(0.01, 0.02, 0.03)
    )
}

# Write io_tsv_lines to `path`, with `sep` between fields, compressed by
# suffix: .gz with gzip, .bgz with bgzip.
io_write_input <- function(path, sep = "\t") {
    lines <- gsub("\t", sep, io_tsv_lines, fixed = TRUE)
    if (endsWith(path, ".bgz")) {
        plain <- sub("\\.bgz$", "", path)
        writeLines(lines, plain)
        Rsamtools::bgzip(plain, dest = path, overwrite = TRUE)
        unlink(plain)
    } else if (endsWith(path, ".gz")) {
        con <- gzfile(path, "w")
        writeLines(lines, con)
        close(con)
    } else {
        writeLines(lines, path)
    }
    path
}

test_that("read_sumstats reads each tabular suffix to the same table", {
    d <- unit_tempdir()
    for (sfx in c(".tsv", ".txt", ".csv", ".tsv.gz", ".txt.gz", ".csv.gz",
                  ".tsv.bgz", ".txt.bgz", ".csv.bgz")) {
        sep <- if (startsWith(sfx, ".csv")) "," else "\t"
        p <- io_write_input(file.path(d, paste0("in", sfx)), sep = sep)
        msg <- if (endsWith(sfx, ".bgz")) "Importing tabular bgz file" else
            "Importing tabular file"
        expect_message(dt <- MungeSumstats::read_sumstats(p), msg)
        expect_identical(dt, io_read_expected(), info = sfx)
    }
})

test_that("read_sumstats reads a space-separated file without a known suffix", {
    d <- unit_tempdir()
    p <- io_write_input(file.path(d, "in.dat"), sep = " ")
    expect_message(dt <- MungeSumstats::read_sumstats(p),
                   "Tabular format detected")
    expect_identical(dt, io_read_expected())
})

test_that("read_sumstats stops on a one-column file without a known suffix", {
    d <- unit_tempdir()
    p <- file.path(d, "in.dat")
    writeLines(c("SNP", "rs1", "rs2"), p)
    expect_error(suppressMessages(MungeSumstats::read_sumstats(p)),
                 "Unrecognized file format")
})

test_that("read_sumstats honours nrows for files and data frames", {
    d <- unit_tempdir()
    p <- io_write_input(file.path(d, "in.tsv"))
    dt <- suppressMessages(MungeSumstats::read_sumstats(p, nrows = 2))
    expect_identical(dt, io_read_expected()[1:2])

    df <- as.data.frame(io_read_expected())
    expect_message(dt <- MungeSumstats::read_sumstats(df, nrows = 2),
                   "Summary statistics passed as R object")
    expect_identical(dt, io_read_expected()[1:2])
    expect_identical(suppressMessages(MungeSumstats::read_sumstats(df)),
                     io_read_expected())
})

test_that("read_sumstats drops empty columns from a file", {
    d <- unit_tempdir()
    p <- file.path(d, "in.tsv")
    # DOT is all ".", NONE all NA and ZERO all 0: each counts as empty.
    # HALF has one NA and one value, so it stays.
    writeLines(c("SNP\tDOT\tNONE\tZERO\tHALF\tP",
                 "rs1\t.\tNA\t0\tNA\t0.1",
                 "rs2\t.\tNA\t0\t5\t0.2"), p)
    dt <- suppressMessages(MungeSumstats::read_sumstats(p))
    expect_identical(dt, data.table::data.table(
        SNP = c("rs1", "rs2"), HALF = c(NA, 5L), P = c(0.1, 0.2)))
})

test_that("read_sumstats standardises headers, makes CHR character and keys SNP", {
    d <- unit_tempdir()
    p <- file.path(d, "in.tsv")
    writeLines(c("rsid\tchromosome\tbase_pair_location\tp_value",
                 "rs2\t1\t200\t0.2",
                 "rs1\t2\t100\t0.1"), p)
    dt <- suppressMessages(
        MungeSumstats::read_sumstats(p, standardise_headers = TRUE))
    expected <- data.table::data.table(
        SNP = c("rs1", "rs2"), CHR = c("2", "1"), BP = c(100L, 200L),
        P = c(0.1, 0.2), key = "SNP")
    expect_identical(dt, expected)
})

test_that("read_sumstats reads a small IEU VCF", {
    p <- unit_vcf_copy()
    dt <- suppressMessages(MungeSumstats::read_sumstats(p))
    # Values come from the fixture; LP is -log10 P. The column names and
    # their order pin the current output (CHROM comes back as "chr").
    expected <- data.table::data.table(
        SNP = c("rs10", "rs20", "rs30"),
        chr = c("1", "1", "2"),
        BP = c(1000L, 2000L, 3000L),
        end = c(1000L, 2000L, 3000L),
        REF = c("A", "C", "G"),
        ALT = c("G", "T", "A"),
        FILTER = "PASS",
        AF = c(0.1, 0.2, 0.3),
        ES = c(0.1, -0.2, 0.3),
        LP = c(2, 3, 4),
        SE = c(0.01, 0.02, 0.03),
        P = 10^-c(2, 3, 4)
    )
    expect_equal(dt, expected)
    expect_identical(vapply(dt, class, ""), vapply(expected, class, ""))
})

test_that("read_header returns the first data row with numeric columns", {
    d <- unit_tempdir()
    p <- file.path(d, "in.txt")
    writeLines(c("SNP\tA1\tP\tSE\tFRQ\tMAF\tBETA\tN",
                 "rs1\tA\t1e-3\t5\t0.5\t0.25\t-1\t100",
                 "rs2\tC\t1e-4\t6\t0.4\t0.2\t1\t200"), p)
    expect_message(h <- MungeSumstats::read_header(p), "Reading header")
    expect_identical(h, data.table::data.table(
        SNP = "rs1", A1 = "A", P = 1e-3, SE = 5, FRQ = 0.5, MAF = 0.25,
        BETA = -1, N = 100L))
    expect_identical(class(h$SE), "numeric")

    expect_message(h <- MungeSumstats::read_header(p, n = NULL),
                   "Reading entire file")
    expect_identical(h$SNP, c("rs1", "rs2"))
    expect_identical(h$N, c(100L, 200L))
})

test_that("read_header reads a header-only file as one row of names", {
    d <- unit_tempdir()
    p <- file.path(d, "in.tsv")
    writeLines("SNP\tA1", p)
    h <- suppressMessages(MungeSumstats::read_header(p))
    # pins the current output: the header line is repeated so fread can
    # parse it, which yields a row holding the column names.
    expect_identical(h, data.table::data.table(SNP = "SNP", A1 = "A1"))
})

test_that("read_header reads a bgzipped tabular file", {
    d <- unit_tempdir()
    p <- io_write_input(file.path(d, "in.tsv.bgz"))
    h <- suppressMessages(MungeSumstats::read_header(p, n = 2L))
    expect_identical(h, io_read_expected()[1:2])
})

test_that("read_header returns VCF lines or the VCF table", {
    p <- unit_vcf_copy()
    raw <- readLines(p)
    h <- suppressMessages(MungeSumstats::read_header(p))
    expect_identical(h, raw)
    h <- suppressMessages(
        MungeSumstats::read_header(p, n = 2L, skip_vcf_metadata = TRUE))
    expect_identical(names(h), c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL",
                                 "FILTER", "INFO", "FORMAT", "TRAIT1"))
    expect_identical(h$ID, c("rs10", "rs20"))
    expect_identical(h$POS, c(1000L, 2000L))
})

test_that("check_tabular counts columns from a header", {
    ct <- MungeSumstats:::check_tabular
    expect_message(expect_true(ct(c("a\tb", "1\t2"))),
                   "Tabular format detected")
    expect_true(suppressMessages(ct(c("a,b", "1,2"))))
    expect_true(suppressMessages(ct(c("a b", "1 2"))))
    expect_false(ct(c("a", "1")))
    expect_true(suppressMessages(ct(data.frame(a = 1, b = 2))))
    expect_false(ct(data.frame(a = 1)))
})

test_that("check_vcf reads the fileformat line", {
    cv <- MungeSumstats:::check_vcf
    expect_message(expect_true(cv(c("##fileformat=VCFv4.2", "#CHROM"))),
                   "VCF format detected")
    expect_true(suppressMessages(cv("##fileformat=vcfv4.0")))
    expect_false(cv(c("SNP\tP", "rs1\t0.1")))
    expect_false(cv("##fileformat=BCF"))
})

test_that("check_numeric converts only P, SE, FRQ, MAF and BETA", {
    dt <- data.table::data.table(
        P = "0.5", SE = "1", FRQ = "0.2", MAF = "0.1", BETA = "-2",
        N = "10", SNP = "rs1")
    out <- MungeSumstats:::check_numeric(dt)
    expect_identical(out, data.table::data.table(
        P = 0.5, SE = 1, FRQ = 0.2, MAF = 0.1, BETA = -2,
        N = "10", SNP = "rs1"))
    # It changes the table in place.
    expect_identical(dt$P, 0.5)
    out <- MungeSumstats:::check_numeric(
        data.table::data.table(N = "10"), cols = "N")
    expect_identical(out$N, 10)
    # With no listed column present the table is returned unchanged.
    dt2 <- data.table::data.table(Z = "1")
    expect_identical(MungeSumstats:::check_numeric(dt2), dt2)
})

test_that("check_empty_cols finds columns of dots, NAs or zeros", {
    dt <- data.table::data.table(
        DOT = c(".", "."), NONE = c(NA, NA), ZERO = c(0, 0),
        HALF = c(NA, 1), MIX = c(".", "a"), FULL = c(1, 2))
    expect_message(
        res <- MungeSumstats:::check_empty_cols(dt),
        "^3 empty column\\(s\\) detected.")
    expect_identical(res, c(DOT = TRUE, NONE = TRUE, ZERO = TRUE))
    # Only the first sampled_rows rows are looked at.
    dt <- data.table::data.table(A = c(0, 0, 5), B = c(1, 2, 3))
    expect_identical(
        MungeSumstats:::check_empty_cols(dt, sampled_rows = 2,
                                         verbose = FALSE),
        c(A = TRUE))
    expect_identical(
        MungeSumstats:::check_empty_cols(dt, sampled_rows = 10,
                                         verbose = FALSE),
        stats::setNames(logical(0), character(0)))
})

test_that("remove_empty_cols drops empty columns in place", {
    dt <- data.table::data.table(SNP = c("rs1", "rs2"), DOT = c(".", "."),
                                 P = c(0.1, 0.2))
    expect_message(MungeSumstats:::remove_empty_cols(dt),
                   "Removing 1 empty columns")
    expect_identical(dt, data.table::data.table(SNP = c("rs1", "rs2"),
                                                P = c(0.1, 0.2)))
    expect_silent(MungeSumstats:::remove_empty_cols(dt, verbose = FALSE))
    expect_identical(names(dt), c("SNP", "P"))
})

test_that("DF_to_dt drops empty columns and flattens sequences", {
    f <- MungeSumstats:::DF_to_dt
    expect_identical(f(data.frame()), data.table::data.table())
    expect_identical(f(data.frame(a = integer(0))), data.table::data.table())
    # An all-NA column is dropped and the rest keep their types.
    out <- f(data.frame(a = c(1, 2), b = c(NA, NA), c = c("x", "y")))
    expect_identical(out, data.table::data.table(a = c(1, 2),
                                                 c = c("x", "y")))
    # A column of "" or "." is dropped too.
    out <- f(data.frame(a = c(1L, 2L), e = c("", ""), d = c(".", ".")))
    expect_identical(out, data.table::data.table(a = c(1L, 2L)))
    # DNA sequences come back as character strings.
    DF <- S4Vectors::DataFrame(
        REF = Biostrings::DNAStringSet(c("A", "CT")),
        ALT = Biostrings::DNAStringSetList(list("G", c("A", "T"))),
        Q = c(NA, NA))
    out <- f(DF)
    expect_identical(out, data.table::data.table(REF = c("A", "CT"),
                                                 ALT = c("G", "A,T")))
})

test_that("DF_to_dt makes every column character when none is empty and types differ", {
    # pins the current output: mapply simplifies equal-length columns to a
    # matrix, so a numeric column becomes character beside a character one.
    out <- MungeSumstats:::DF_to_dt(data.frame(a = c(1, 2), c = c("x", "y")))
    expect_identical(out, data.table::data.table(a = c("1", "2"),
                                                 c = c("x", "y")))
})

test_that("read_log_pval turns -log10 P into P", {
    f <- MungeSumstats:::read_log_pval
    dt <- data.table::data.table(SNP = c("rs1", "rs2"), LP = c(2, 3))
    expect_message(out <- f(dt), "sumstats has -log10 P-values")
    expect_identical(names(out), "sumstats_dt")
    expect_identical(names(out$sumstats_dt), c("SNP", "LP", "P"))
    expect_equal(out$sumstats_dt$P, c(0.01, 0.001))
    # Mixed case and other spellings of the column are found.
    for (nm in c("log10_p", "-LOG10_PVAL", "Log10P", "-log10 p")) {
        dt <- data.table::data.table(x = c(1, 4))
        data.table::setnames(dt, "x", nm)
        out <- suppressMessages(f(dt, return_list = FALSE))
        expect_equal(out$P, c(0.1, 1e-4), info = nm)
    }
})

test_that("read_log_pval reads all-negative values as log10 P", {
    dt <- data.table::data.table(LOG10_P = c(-2, -3, NA))
    out <- suppressMessages(
        MungeSumstats:::read_log_pval(dt, return_list = FALSE))
    expect_equal(out$P, c(0.01, 0.001, NA))
})

test_that("read_log_pval sets P to 0 on underflow and says so", {
    dt <- data.table::data.table(LP = c(400, 1))
    expect_message(
        out <- MungeSumstats:::read_log_pval(dt, return_list = FALSE),
        "1 p-values are below ~4.9e-324.*'LP' column")
    expect_equal(out$P, c(0, 0.1))
    expect_identical(out$LP, c(400, 1))
})

test_that("read_log_pval leaves a table without a log P column alone", {
    dt <- data.table::data.table(SNP = "rs1", P = 0.5)
    expect_silent(out <- MungeSumstats:::read_log_pval(dt,
                                                       return_list = FALSE))
    expect_identical(out, data.table::data.table(SNP = "rs1", P = 0.5))
})
