# format_sumstats tests for the input, header, structure and output
# arguments. Every call goes through unit_format(), which skips without
# the GRCh37 reference packages and switches every reference step off.

# The returned table for unit_sumstats(): input order kept, CHR made
# character, keyed on SNP.
io_fmt_expected <- function() {
    data.table::data.table(
        SNP = c("rs1", "rs2", "rs3"),
        CHR = c("1", "1", "2"),
        BP = c(100L, 200L, 300L),
        A1 = c("A", "C", "G"),
        A2 = c("G", "T", "A"),
        BETA = c(0.1, -0.2, 0.3),
        SE = c(0.01, 0.02, 0.03),
        P = c(0.01, 0.02, 0.03),
        key = "SNP"
    )
}

io_fmt_lines <- function(sep = "\t") {
    gsub("\t", sep, c(
        "SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP",
        "rs1\t1\t100\tA\tG\t0.1\t0.01\t0.01",
        "rs2\t1\t200\tC\tT\t-0.2\t0.02\t0.02",
        "rs3\t2\t300\tG\tA\t0.3\t0.03\t0.03"
    ), fixed = TRUE)
}

io_classes <- function(dt) vapply(dt, function(x) class(x)[1], "")

test_that("format_sumstats returns and writes a clean table unchanged", {
    d <- unit_tempdir()
    sp <- file.path(d, "out.tsv.gz")
    out <- unit_format(unit_sumstats(), save_path = sp)
    expect_identical(out, io_fmt_expected())
    expect_identical(io_classes(out), c(
        SNP = "character", CHR = "character", BP = "integer",
        A1 = "character", A2 = "character", BETA = "numeric",
        SE = "numeric", P = "numeric"))
    expect_identical(readLines(sp), io_fmt_lines())
    expect_identical(readBin(sp, "raw", 2L), as.raw(c(0x1f, 0x8b)))
})

test_that("format_sumstats returns the save path when return_data is FALSE", {
    d <- unit_tempdir()
    sp <- file.path(d, "out.tsv.gz")
    out <- unit_format(unit_sumstats(), save_path = sp, return_data = FALSE)
    expect_identical(out, sp)
    expect_identical(readLines(sp), io_fmt_lines())
})

test_that("format_sumstats puts SNP, CHR, BP, A1, A2 first and keeps the rest in input order", {
    dt <- data.table::data.table(
        P = c(0.01, 0.02, 0.03), BETA = c(0.1, -0.2, 0.3),
        A2 = c("G", "T", "A"), SNP = c("rs1", "rs2", "rs3"),
        INFO = c(0.95, 0.96, 0.97), BP = c(100L, 200L, 300L),
        A1 = c("A", "C", "G"), SE = c(0.01, 0.02, 0.03),
        CHR = c(1L, 1L, 2L), FRQ = c(0.1, 0.2, 0.3), N = c(100L, 200L, 300L))
    out <- unit_format(dt)
    expected <- data.table::data.table(
        SNP = c("rs1", "rs2", "rs3"), CHR = c("1", "1", "2"),
        BP = c(100L, 200L, 300L), A1 = c("A", "C", "G"),
        A2 = c("G", "T", "A"), P = c(0.01, 0.02, 0.03),
        BETA = c(0.1, -0.2, 0.3), INFO = c(0.95, 0.96, 0.97),
        SE = c(0.01, 0.02, 0.03), FRQ = c(0.1, 0.2, 0.3),
        N = c(100L, 200L, 300L), key = "SNP")
    expect_identical(out, expected)
})

test_that("format_sumstats sorts rows by CHR then BP", {
    dt <- unit_sumstats(SNP = c("rs9", "rs5", "rs7"), CHR = c("2", "1", "1"),
                        BP = c(50L, 300L, 200L))
    d <- unit_tempdir()
    sp <- file.path(d, "out.tsv")
    out <- unit_format(data.table::copy(dt), save_path = sp)
    expected <- data.table::data.table(
        SNP = c("rs7", "rs5", "rs9"), CHR = c("1", "1", "2"),
        BP = c(200L, 300L, 50L), A1 = c("G", "C", "A"),
        A2 = c("A", "T", "G"), BETA = c(0.3, -0.2, 0.1),
        SE = c(0.03, 0.02, 0.01), P = c(0.03, 0.02, 0.01))
    # Sorting by position drops the SNP key.
    expect_identical(out, expected)
    expect_identical(readLines(sp), c(
        "SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP",
        "rs7\t1\t200\tG\tA\t0.3\t0.03\t0.03",
        "rs5\t1\t300\tC\tT\t-0.2\t0.02\t0.02",
        "rs9\t2\t50\tA\tG\t0.1\t0.01\t0.01"))
    # pins the current output: unsorted, the rows come back keyed and
    # ordered by SNP, not in input order.
    out <- unit_format(data.table::copy(dt), sort_coordinates = FALSE)
    data.table::setkeyv(expected, "SNP")
    expect_identical(out, expected)
})

test_that("format_sumstats takes a data.frame and leaves it alone", {
    df <- as.data.frame(unit_sumstats())
    before <- data.table::copy(df)
    out <- unit_format(df)
    expect_identical(out, io_fmt_expected())
    expect_identical(df, before)
})

test_that("format_sumstats reads every supported tabular suffix", {
    d <- unit_tempdir()
    lines <- io_fmt_lines()
    for (sfx in c(".tsv", ".txt", ".csv", ".tsv.gz", ".txt.gz", ".csv.gz",
                  ".tsv.bgz", ".txt.bgz", ".csv.bgz")) {
        sep <- if (startsWith(sfx, ".csv")) "," else "\t"
        p <- file.path(d, paste0("in", sfx))
        if (endsWith(sfx, ".bgz")) {
            plain <- sub("\\.bgz$", "", p)
            writeLines(gsub("\t", sep, lines, fixed = TRUE), plain)
            Rsamtools::bgzip(plain, dest = p, overwrite = TRUE)
        } else if (endsWith(sfx, ".gz")) {
            con <- gzfile(p, "w")
            writeLines(gsub("\t", sep, lines, fixed = TRUE), con)
            close(con)
        } else {
            writeLines(gsub("\t", sep, lines, fixed = TRUE), p)
        }
        out <- unit_format(p)
        expect_identical(out, io_fmt_expected(), info = sfx)
    }
})

test_that("format_sumstats reads an IEU VCF", {
    p <- unit_vcf_copy()
    out <- unit_format(p)
    # Values from the fixture, P = 10^-LP. REF maps to A1, ALT to A2, ES to
    # BETA and AF to FRQ; END, FILTER and LP stay as extra columns.
    expected <- data.table::data.table(
        SNP = c("rs10", "rs20", "rs30"), CHR = c("1", "1", "2"),
        BP = c(1000L, 2000L, 3000L), A1 = c("A", "C", "G"),
        A2 = c("G", "T", "A"), END = c(1000L, 2000L, 3000L),
        FILTER = "PASS", FRQ = c(0.1, 0.2, 0.3), BETA = c(0.1, -0.2, 0.3),
        LP = c(2, 3, 4), SE = c(0.01, 0.02, 0.03), P = 10^-c(2, 3, 4),
        key = "SNP")
    expect_equal(out, expected)
    expect_identical(io_classes(out), io_classes(expected))
})

test_that("format_sumstats upper-cases a user mapping file's entries", {
    map <- MungeSumstats:::sumstatsColHeaders
    map <- rbind(map, data.frame(Uncorrected = "my_pvalue", Corrected = "P"))
    dt <- unit_sumstats(P = NULL, my_pvalue = c(0.01, 0.02, 0.03))
    out <- unit_format(dt, mapping_file = map)
    expect_identical(out, io_fmt_expected())
    # Without the extra entry there is no P column.
    expect_error(unit_format(dt), "Cannot find a P column")
})

test_that("format_sumstats maps ES to BETA unless es_is_beta is FALSE", {
    dt <- unit_sumstats(BETA = NULL, ES = c(0.1, -0.2, 0.3))
    out <- unit_format(dt)
    expected <- io_fmt_expected()
    data.table::setcolorder(expected, c("SNP", "CHR", "BP", "A1", "A2", "SE",
                                        "P", "BETA"))
    expect_identical(out, expected)

    dt <- unit_sumstats(BETA = NULL, ES = c(0.1, -0.2, 0.3), Z = c(1, 2, 3))
    out <- unit_format(dt, es_is_beta = FALSE)
    expect_identical(names(out), c("SNP", "CHR", "BP", "A1", "A2", "SE", "P",
                                   "ES", "Z"))
    expect_identical(out$ES, c(0.1, -0.2, 0.3))
    # ES alone is not a signed statistic.
    expect_error(unit_format(unit_sumstats(BETA = NULL, ES = c(1, 2, 3)),
                             es_is_beta = FALSE),
                 "cannot find a column name representing signed statistic")
})

test_that("format_sumstats picks the trait named by analysis_trait", {
    dt <- unit_sumstats(P = NULL, BETA = NULL,
                        P_T1 = c(0.1, 0.2, 0.3), BETA_T1 = c(1, 2, 3),
                        P_T2 = c(0.4, 0.5, 0.6), BETA_T2 = c(4, 5, 6))
    out <- unit_format(dt, analysis_trait = "T2")
    expect_identical(names(out), c("SNP", "CHR", "BP", "A1", "A2", "SE",
                                   "P_T1", "BETA_T1", "P", "BETA"))
    expect_identical(out$P, c(0.4, 0.5, 0.6))
    expect_identical(out$BETA, c(4, 5, 6))
    expect_error(unit_format(dt), "Inputted analysis_trait not one of these")
    expect_error(unit_format(dt, analysis_trait = "T3"),
                 "Inputted analysis_trait not one of these")
    # Ignoring the traits leaves no P column.
    expect_error(unit_format(dt, ignore_multi_trait = TRUE),
                 "Cannot find a P column")
})

test_that("format_sumstats keeps trait columns as extras when ignore_multi_trait is TRUE", {
    dt <- unit_sumstats(P_T1 = c(0.1, 0.2, 0.3), P_T2 = c(0.4, 0.5, 0.6))
    out <- unit_format(dt, ignore_multi_trait = TRUE)
    expect_identical(names(out), c(names(io_fmt_expected()), "P_T1", "P_T2"))
    expect_identical(out$P, c(0.01, 0.02, 0.03))
})

test_that("format_sumstats keeps the first RSID or drops the row with remove_multi_rs_snp", {
    d <- unit_tempdir()
    dt <- unit_sumstats(SNP = c("rs1;rs9", "rs2", "rs3"))
    out <- unit_format(dt)
    expect_identical(out, io_fmt_expected())

    out <- unit_format(dt, remove_multi_rs_snp = TRUE,
                       log_folder_ind = TRUE, log_folder = d)
    expect_identical(names(out), c("sumstats", "log_files"))
    expect_identical(out$sumstats, io_fmt_expected()[2:3])
    log_path <- file.path(d, "snp_multi_rs_one_row.tsv.gz")
    expect_identical(out$log_files, list(snp_multi_rs_one_row = log_path))
    expect_identical(readLines(log_path), c(
        "SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP",
        "rs1;rs9\t1\t100\tA\tG\t0.1\t0.01\t0.01"))
})

test_that("format_sumstats drops NA rows by drop_na_cols and logs them", {
    d <- unit_tempdir()
    dt <- unit_sumstats(BETA = c(0.1, NA, 0.3), EXTRA = c(NA, 1, 2))
    sp <- file.path(d, "out.tsv.gz")
    out <- unit_format(dt, save_path = sp, log_folder_ind = TRUE,
                       log_folder = file.path(d, "logs"))
    expected <- io_fmt_expected()[c(1, 3)][, EXTRA := c(NA, 2)]
    expect_identical(out$sumstats, expected)
    log_path <- file.path(d, "logs", "missing_data.tsv.gz")
    expect_identical(out$log_files, list(missing_data = log_path))
    expect_identical(readLines(log_path), c(
        "SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP\tEXTRA",
        "rs2\t1\t200\tC\tT\tNA\t0.02\t0.02\t1"))
    expect_identical(readLines(sp), c(
        "SNP\tCHR\tBP\tA1\tA2\tBETA\tSE\tP\tEXTRA",
        "rs1\t1\t100\tA\tG\t0.1\t0.01\t0.01\tNA",
        "rs3\t2\t300\tG\tA\t0.3\t0.03\t0.03\t2"))

    # Only P checked: the NA BETA row stays.
    out <- unit_format(dt, drop_na_cols = "P")
    expect_identical(out$SNP, c("rs1", "rs2", "rs3"))
    expect_identical(out$BETA, c(0.1, NA, 0.3))

    # Every column checked: the NA EXTRA row goes too.
    out <- suppressMessages(MungeSumstats::format_sumstats(
        dt, ref_genome = "GRCh37", on_ref_genome = FALSE,
        infer_eff_direction = FALSE, bi_allelic_filter = FALSE,
        allele_flip_check = FALSE, return_data = TRUE, nThread = 1L,
        save_path = tempfile(fileext = ".tsv.gz"), drop_na_cols = NULL))
    expect_identical(out$SNP, "rs3")
})

test_that("format_sumstats writes logs with the save_path extension and separator", {
    d <- unit_tempdir()
    dt <- unit_sumstats(BETA = c(0.1, NA, 0.3))
    out <- unit_format(dt, save_path = file.path(d, "out.csv"),
                       log_folder_ind = TRUE, log_folder = d)
    log_path <- file.path(d, "missing_data.csv")
    expect_identical(out$log_files, list(missing_data = log_path))
    expect_identical(readLines(log_path), c(
        "SNP,CHR,BP,A1,A2,BETA,SE,P", "rs2,1,200,C,T,,0.02,0.02"))
    expect_identical(readLines(file.path(d, "out.csv")),
                     io_fmt_lines(",")[c(1, 2, 4)])
})

test_that("format_sumstats writes each supported tabular save_path", {
    d <- unit_tempdir()
    for (sfx in c(".tsv", ".txt", ".csv", ".tsv.gz", ".txt.gz", ".csv.gz",
                  ".tsv.bgz", ".txt.bgz", ".csv.bgz")) {
        sep <- if (startsWith(sfx, ".csv")) "," else "\t"
        sp <- file.path(d, paste0("out", sfx))
        out <- unit_format(unit_sumstats(), save_path = sp,
                           return_data = FALSE)
        expect_identical(out, sp, info = sfx)
        expect_identical(readLines(sp), io_fmt_lines(sep), info = sfx)
        # A .bgz save_path is left out here: see bugs/bgz-save-path-not-compressed.
        if (!endsWith(sfx, ".bgz")) {
            is_gz <- identical(readBin(sp, "raw", 2L),
                               as.raw(c(0x1f, 0x8b)))
            expect_identical(is_gz, endsWith(sfx, ".gz"), info = sfx)
        }
    }
})

test_that("format_sumstats writes tabular .tsv.gz for a VCF save_path when write_vcf is FALSE", {
    d <- unit_tempdir()
    out <- unit_format(unit_sumstats(), save_path = file.path(d, "out.vcf.gz"),
                       return_data = FALSE)
    expect_identical(out, file.path(d, "out.tsv.gz"))
    expect_identical(readLines(out), io_fmt_lines())
    expect_false(file.exists(file.path(d, "out.vcf.gz")))
})

test_that("format_sumstats writes a VCF when write_vcf is TRUE", {
    d <- unit_tempdir()
    out <- unit_format(unit_sumstats(), save_path = file.path(d, "out.tsv.gz"),
                       write_vcf = TRUE, return_data = FALSE)
    expect_identical(out, file.path(d, "out.vcf.bgz"))
    lines <- readLines(out)
    expect_match(lines[1], "^##fileformat=VCFv4")
    expect_identical(lines[!startsWith(lines, "##")], c(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tGWAS",
        "1\t100\t.\tA\tG\t.\t.\t.\tSNP:BETA:SE:P\trs1:0.1:0.01:0.01",
        "1\t200\t.\tC\tT\t.\t.\t.\tSNP:BETA:SE:P\trs2:-0.2:0.02:0.02",
        "2\t300\t.\tG\tA\t.\t.\t.\tSNP:BETA:SE:P\trs3:0.3:0.03:0.03"))
    # The returned table is not affected by the VCF output.
    out <- unit_format(unit_sumstats(), save_path = file.path(d, "o2.vcf.gz"),
                       write_vcf = TRUE)
    expect_identical(out, io_fmt_expected())
})

test_that("format_sumstats writes an IEU OpenGWAS VCF with RSID, ES, SE and LP", {
    d <- unit_tempdir()
    out <- unit_format(unit_sumstats(EXTRA = 1:3),
                       save_path = file.path(d, "out.vcf.gz"),
                       write_vcf = TRUE, save_format = "openGWAS",
                       return_data = FALSE)
    lines <- readLines(out)
    body <- lines[!startsWith(lines, "#")]
    fields <- data.table::tstrsplit(body, "\t")
    expect_identical(fields[[1]], c("1", "1", "2"))
    expect_identical(fields[[2]], c("100", "200", "300"))
    expect_identical(fields[[4]], c("A", "C", "G"))
    expect_identical(fields[[5]], c("G", "T", "A"))
    expect_identical(fields[[8]], c("RSID=rs1", "RSID=rs2", "RSID=rs3"))
    expect_identical(fields[[9]], rep("ES:SE:LP", 3))
    vals <- data.table::tstrsplit(fields[[10]], ":", type.convert = TRUE)
    expect_equal(vals[[1]], c(0.1, -0.2, 0.3))
    expect_equal(vals[[2]], c(0.01, 0.02, 0.03))
    expect_equal(vals[[3]], -log10(c(0.01, 0.02, 0.03)), tolerance = 1e-5)
    expect_error(unit_format(unit_sumstats(), save_format = "openGWAS"),
                 "IEU OpenGWAS format only available when saving as VCF")
})

test_that("format_sumstats tabix-indexes the output when tabix_index is TRUE", {
    d <- unit_tempdir()
    expect_message(
        out <- unit_format(unit_sumstats()[c(3, 1, 2)],
                           save_path = file.path(d, "out.tsv.gz"),
                           tabix_index = TRUE, sort_coordinates = FALSE,
                           return_data = FALSE, quiet = FALSE),
        "Setting `sort_coordinates=TRUE` in order to tabix-index results")
    expect_identical(out, file.path(d, "out.tsv.bgz"))
    expect_true(file.exists(paste0(out, ".tbi")))
    expect_identical(readLines(out), io_fmt_lines())
    hit <- Rsamtools::scanTabix(out, param = GenomicRanges::GRanges(
        "1:150-250"))[[1]]
    expect_identical(hit, io_fmt_lines()[3])
})

test_that("format_sumstats returns GRanges or VRanges on request", {
    gr <- unit_format(unit_sumstats(), return_format = "GRanges")
    expect_s4_class(gr, "GRanges")
    expect_identical(as.character(GenomicRanges::seqnames(gr)),
                     c("1", "1", "2"))
    expect_identical(GenomicRanges::start(gr), c(100L, 200L, 300L))
    expect_identical(as.data.frame(GenomicRanges::mcols(gr)), data.frame(
        SNP = c("rs1", "rs2", "rs3"), A1 = c("A", "C", "G"),
        A2 = c("G", "T", "A"), BETA = c(0.1, -0.2, 0.3),
        SE = c(0.01, 0.02, 0.03), P = c(0.01, 0.02, 0.03)))

    vr <- unit_format(unit_sumstats(), return_format = "VRanges")
    expect_s4_class(vr, "VRanges")
    expect_identical(VariantAnnotation::ref(vr), c("A", "C", "G"))
    expect_identical(as.character(VariantAnnotation::alt(vr)),
                     c("G", "T", "A"))
    expect_identical(as.data.frame(GenomicRanges::mcols(vr)), data.frame(
        SNP = c("rs1", "rs2", "rs3"), BETA = c(0.1, -0.2, 0.3),
        SE = c(0.01, 0.02, 0.03), P = c(0.01, 0.02, 0.03)))
})

test_that("format_sumstats returns log paths when log_folder_ind is TRUE and nothing is dropped", {
    d <- unit_tempdir()
    out <- unit_format(unit_sumstats(), log_folder_ind = TRUE,
                       log_folder = file.path(d, "logs"))
    expect_identical(out, list(sumstats = io_fmt_expected(),
                               log_files = list()))
    expect_true(dir.exists(file.path(d, "logs")))
    expect_identical(list.files(file.path(d, "logs")), character(0))
    out <- unit_format(unit_sumstats(), log_folder_ind = TRUE,
                       return_data = FALSE,
                       save_path = file.path(d, "out.tsv"))
    expect_identical(out, list(sumstats = file.path(d, "out.tsv"),
                               log_files = list()))
})

test_that("format_sumstats saves its messages when log_mungesumstats_msgs is TRUE", {
    d <- unit_tempdir()
    sp <- file.path(d, "study.tsv.gz")
    sink_before <- sink.number(type = "message")
    out <- suppressWarnings(unit_format(
        unit_sumstats(), save_path = sp, log_mungesumstats_msgs = TRUE,
        log_folder = d, quiet = FALSE))
    expect_identical(sink.number(type = "message"), sink_before)
    msg_path <- file.path(d, "study_log_msg.txt")
    out_path <- file.path(d, "study_log_output.txt")
    expect_identical(out, list(
        sumstats = io_fmt_expected(),
        log_files = list(MungeSumstats_log_msg = msg_path,
                         MungeSumstats_log_output = out_path)))
    msgs <- readLines(msg_path)
    expect_identical(sum(msgs == "Summary statistics report:"), 2L)
    expect_true("   - 3 rows (100% of original 3 rows)" %in% msgs)
    expect_true(file.exists(out_path))
})

test_that("format_sumstats reuses a saved file unless force_new is TRUE", {
    d <- unit_tempdir()
    sp <- file.path(d, "out.tsv.gz")
    unit_format(unit_sumstats(), save_path = sp)
    other <- unit_sumstats(BETA = c(9, 9, 9))
    expect_message(
        out <- unit_format(other, save_path = sp, quiet = FALSE),
        "Importing previously formatted file")
    # pins the current output: the cached file is read back by fread, so CHR
    # is integer and the table has no key.
    cached <- io_fmt_expected()
    data.table::setkey(cached, NULL)
    cached[, CHR := as.integer(CHR)]
    expect_identical(out, cached)
    expect_identical(readLines(sp), io_fmt_lines())
    out <- unit_format(other, save_path = sp, return_data = FALSE)
    expect_identical(out, sp)

    out <- unit_format(other, save_path = sp, force_new = TRUE)
    expect_identical(out$BETA, c(9, 9, 9))
    expect_identical(readLines(sp)[2], "rs1\t1\t100\tA\tG\t9\t0.01\t0.01")
})

test_that("format_sumstats gives the same output with 1 and 4 threads", {
    d <- unit_tempdir()
    dt <- unit_sumstats(INFO = c(0.95, 0.99, 0.91), N = c(10L, 20L, 30L))
    out1 <- unit_format(data.table::copy(dt), nThread = 1L,
                        save_path = file.path(d, "t1.tsv"))
    out4 <- unit_format(data.table::copy(dt), nThread = 4L,
                        save_path = file.path(d, "t4.tsv"))
    expect_identical(out1, out4)
    expect_identical(readBin(file.path(d, "t1.tsv"), "raw", 1e5),
                     readBin(file.path(d, "t4.tsv"), "raw", 1e5))
})

test_that("format_sumstats stops on deprecated and invalid arguments", {
    expect_error(unit_format(unit_sumstats(), ldsc_format = TRUE),
                 "`ldsc_format` has been deprecated")
    expect_error(unit_format(unit_sumstats(), rmv_chrPrefix = TRUE),
                 "The parameter rmv_chrPrefix is now deprecated")
    expect_error(unit_format(unit_sumstats(), save_format = "plink"),
                 "save_format must be NULL or one of LDSC or openGWAS")
    expect_error(unit_format(unit_sumstats(), return_format = "tibble"),
                 "can only output as data.table, GRanges or VRanges")
    expect_error(unit_format(unit_sumstats(), log_folder_ind = "yes"),
                 "log_folder_ind must be either TRUE or FALSE")
    expect_error(unit_format(unit_sumstats(), es_is_beta = 1),
                 "es_is_beta must be either TRUE or FALSE")
    expect_error(unit_format(file.path(tempdir(), "none.tsv")),
                 "Path to GWAS sumstats is not valid")
    expect_error(unit_format(unit_sumstats(),
                             save_path = file.path(tempdir(), "o.xlsx")),
                 "save_path file format not recognized")
})
