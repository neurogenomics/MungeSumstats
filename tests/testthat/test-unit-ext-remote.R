# Unit tests for the functions that reach remote services: find_sumstats,
# import_sumstats, download_vcf, downloader, axel, plus list_sumstats,
# parse_genome_build and register_cores.
# OpenGWAS (ieugwasr) is mocked; the only real network test skips offline,
# on CRAN, and whenever OpenGWAS refuses the call (it needs a token).

ext_meta <- function() {
    data.frame(
        id = c("a", "b", "c", "d", "e"),
        trait = c("Height", "height", "Asthma", "BMI", "Height"),
        year = c(2018, 2020, 2015, 2019, 2021),
        consortium = c("GIANT", "UKB", "TAGC", "GIANT", "UKB"),
        author = c("Wood", "Neale", "Demenais", "Locke", "Neale"),
        population = c("European", "European", "Mixed", "European", "East Asian"),
        category = "Trait",
        subcategory = c("Anthropometric", "Anthropometric", "Immune",
                        "Anthropometric", "Anthropometric"),
        build = c("HG19/GRCh37", "HG19/GRCh37", "HG19/GRCh37", "HG38/GRCh38",
                  "HG19/GRCh37"),
        pmid = c(1, 2, 3, 4, 5),
        nsnp = c(2e6, 1e7, 5e5, 2e6, NA),
        sample_size = c(250000, NA, NA, 300000, 1000),
        ncase = c(NA, NA, 20000, NA, NA),
        ncontrol = c(NA, NA, 100000, NA, NA),
        stringsAsFactors = FALSE
    )
}

ext_mock_gwasinfo <- function(env = parent.frame()) {
    testthat::local_mocked_bindings(
        gwasinfo = function(id = NULL, ...) {
            m <- ext_meta()
            if (is.null(id)) m else m[m$id %in% id, ]
        },
        .package = "ieugwasr", .env = env
    )
}

test_that("find_sumstats sorts by trait then N and adds N and query", {
    ext_mock_gwasinfo()
    res <- suppressMessages(MungeSumstats::find_sumstats())
    expect_s3_class(res, "data.table")
    # N = sample_size, else ncase + ncontrol, else NA. Rows are sorted by
    # trait ascending (setorderv sorts in C locale, so "Height" comes before
    # "height") and then by N descending
    expect_identical(res$id, c("c", "d", "a", "e", "b"))
    expect_equal(res$N, c(120000, 300000, 250000, 1000, NA))
    expect_identical(names(res), c(names(ext_meta()), "N", "query"))
    expect_true(is.list(res$query))
})

test_that("find_sumstats filters on substrings, case-insensitively", {
    ext_mock_gwasinfo()
    f <- function(...) suppressMessages(MungeSumstats::find_sumstats(...))
    expect_setequal(f(traits = "height")$id, c("a", "b", "e"))
    expect_setequal(f(traits = c("asthma", "bmi"))$id, c("c", "d"))
    expect_setequal(f(years = 2020:2021)$id, c("b", "e"))
    expect_setequal(f(consortia = "giant")$id, c("a", "d"))
    expect_setequal(f(authors = "neale")$id, c("b", "e"))
    expect_setequal(f(populations = "asian")$id, "e")
    expect_setequal(f(subcategories = "immune")$id, "c")
    expect_setequal(f(builds = "grch38")$id, "d")
    expect_setequal(f(pmids = c(2, 5))$id, c("b", "e"))
    expect_setequal(f(traits = "height", populations = "european")$id,
                    c("a", "b"))
    expect_setequal(f(ids = c("a", "c"))$id, c("a", "c"))
    expect_identical(nrow(f(traits = "no such trait")), 0L)
})

test_that("find_sumstats size filters drop or keep NA rows", {
    ext_mock_gwasinfo()
    f <- function(...) suppressMessages(MungeSumstats::find_sumstats(...))
    expect_setequal(f(min_sample_size = 2e5)$id, c("a", "d"))
    expect_setequal(f(min_sample_size = 2e5, include_NAs = TRUE)$id,
                    c("a", "b", "c", "d"))
    expect_setequal(f(min_ncase = 1)$id, "c")
    expect_setequal(f(min_ncontrol = 1, include_NAs = TRUE)$id,
                    c("a", "b", "c", "d", "e"))
    expect_setequal(f(min_nsnp = 1e6)$id, c("a", "b", "d"))
    expect_setequal(f(min_nsnp = 1e6, include_NAs = TRUE)$id,
                    c("a", "b", "d", "e"))
})

test_that("find_sumstats adds missing ncase and ncontrol columns for ids", {
    testthat::local_mocked_bindings(
        gwasinfo = function(id = NULL, ...) {
            m <- ext_meta()
            m$ncase <- NULL
            m$ncontrol <- NULL
            m[m$id %in% id, ]
        },
        .package = "ieugwasr"
    )
    res <- suppressMessages(MungeSumstats::find_sumstats(ids = c("a", "b")))
    expect_true(all(c("ncase", "ncontrol") %in% names(res)))
    expect_true(all(is.na(res$ncase)))
    expect_equal(res[id == "a"]$N, 250000)
    expect_true(is.na(res[id == "b"]$N))
})

test_that("find_sumstats against OpenGWAS (network, token-dependent)", {
    skip_on_cran()
    skip_if_offline()
    skip_if_not_installed("ieugwasr")
    res <- tryCatch(
        suppressWarnings(suppressMessages(
            MungeSumstats::find_sumstats(ids = "ieu-a-2"))),
        error = function(e) e)
    if (inherits(res, "error") || !is.data.frame(res) || nrow(res) == 0 ||
        !"id" %in% names(res)) {
        skip("OpenGWAS refused the request or returned nothing")
    }
    expect_identical(res$id, "ieu-a-2")
    expect_true(all(c("trait", "N", "query") %in% names(res)))
})

test_that("import_sumstats rejects an unknown download_method", {
    expect_error(MungeSumstats::import_sumstats(ids = "x",
                                                download_method = "wget"),
                 "download_method must be")
})

test_that("import_sumstats builds the paths it hands to format_sumstats", {
    calls <- list()
    testthat::local_mocked_bindings(
        gwasinfo_files = function(id, ...) {
            list(paste0("https://example.org/", id, "/", id,
                        c(".vcf.gz", ".vcf.gz.tbi")))
        },
        .package = "ieugwasr"
    )
    testthat::local_mocked_bindings(
        download_vcf = function(vcf_urls, vcf_dir, ...) {
            list(save_path = file.path(vcf_dir, basename(vcf_urls[1])),
                 index_path = file.path(vcf_dir, basename(vcf_urls[2])))
        },
        format_sumstats = function(path, save_path, log_folder, force_new,
                                   nThread, ...) {
            calls[[length(calls) + 1]] <<- c(
                list(path = path, save_path = save_path,
                     log_folder = log_folder, force_new = force_new,
                     nThread = nThread), list(...))
            save_path
        },
        message_parallel = function(...) NULL,
        .package = "MungeSumstats"
    )
    save_dir <- unit_tempdir()
    vcf_dir <- unit_tempdir()
    res <- suppressMessages(MungeSumstats::import_sumstats(
        ids = c("ieu-a-1", "ieu-a-2", "ieu-a-1"), save_dir = save_dir,
        vcf_dir = vcf_dir, ref_genome = "GRCh37"))
    # duplicated ids are processed once, in order
    expect_identical(names(res), c("ieu-a-1", "ieu-a-2"))
    expect_identical(res[["ieu-a-1"]],
                     file.path(save_dir, "ieu-a-1", "ieu-a-1.tsv.gz"))
    expect_length(calls, 2)
    expect_identical(calls[[1]]$path, file.path(vcf_dir, "ieu-a-1.vcf.gz"))
    expect_identical(calls[[1]]$log_folder,
                     file.path(save_dir, "ieu-a-1", "logs"))
    expect_identical(calls[[1]]$ref_genome, "GRCh37")
    expect_false(calls[[1]]$force_new)
    expect_true(dir.exists(file.path(save_dir, "ieu-a-2", "logs")))
    # write_vcf keeps the .vcf.gz name
    calls <- list()
    res <- suppressMessages(MungeSumstats::import_sumstats(
        ids = "ieu-a-3", save_dir = save_dir, vcf_dir = vcf_dir,
        write_vcf = TRUE))
    expect_identical(res[["ieu-a-3"]],
                     file.path(save_dir, "ieu-a-3", "ieu-a-3.vcf.gz"))
})

test_that("download_vcf without download returns the remote URLs", {
    urls <- c("https://example.org/t1/x.vcf.gz",
              "https://example.org/t2/x.vcf.gz.tbi")
    testthat::local_mocked_bindings(
        downloader = function(...) stop("should not download"),
        .package = "MungeSumstats")
    vcf_dir <- unit_tempdir()
    expect_message(out <- MungeSumstats::download_vcf(
        vcf_urls = urls, vcf_dir = vcf_dir, vcf_download = FALSE),
        "Using remote file without downloading")
    expect_identical(out, list(save_path = urls[1], index_path = urls[2]))
    # a local file is used in place, with the index path given
    local <- file.path(vcf_dir, "y.vcf.gz")
    file.create(local)
    out2 <- suppressMessages(MungeSumstats::download_vcf(
        vcf_urls = c(local, paste0(local, ".tbi"))))
    expect_identical(out2, list(save_path = local,
                                index_path = paste0(local, ".tbi")))
})

test_that("download_vcf re-downloads with force_new", {
    calls <- character()
    testthat::local_mocked_bindings(
        downloader = function(input_url, output_path, force_overwrite, ...) {
            calls <<- c(calls, paste(input_url, force_overwrite))
            f <- file.path(output_path, basename(input_url))
            file.create(f)
            f
        },
        .package = "MungeSumstats")
    vcf_dir <- file.path(unit_tempdir(), "new", "dir")
    urls <- c("https://example.org/x.vcf.gz",
              "https://example.org/x.vcf.gz.tbi")
    out <- suppressMessages(MungeSumstats::download_vcf(urls,
                                                        vcf_dir = vcf_dir))
    expect_true(dir.exists(vcf_dir))
    expect_identical(out$save_path, file.path(vcf_dir, "x.vcf.gz"))
    suppressMessages(MungeSumstats::download_vcf(urls, vcf_dir = vcf_dir,
                                                 force_new = TRUE))
    expect_identical(calls, c(paste(urls, FALSE), paste(urls, TRUE)))
})

test_that("downloader copies a file:// URL with download.file", {
    src <- file.path(unit_tempdir(), "src.txt")
    writeLines(c("line 1", "line 2"), src)
    out_dir <- unit_tempdir()
    expect_message(
        out <- suppressWarnings(MungeSumstats:::downloader(
            input_url = paste0("file://", src), output_path = out_dir,
            download_method = "download.file", quiet = TRUE)),
        "Downloading with download.file")
    expect_identical(out, file.path(out_dir, "src.txt"))
    expect_identical(readLines(out), c("line 1", "line 2"))
})

# A stand-in axel on PATH: it records its arguments and writes the file
# named after -o, so axel() and downloader() run without the network.
ext_fake_axel <- function(env = parent.frame()) {
    bin <- unit_tempdir(env = env)
    log <- file.path(bin, "args.txt")
    script <- file.path(bin, "axel")
    writeLines(c(
        "#!/bin/sh",
        sprintf("echo \"$@\" >> '%s'", log),
        "out=''",
        "while [ $# -gt 0 ]; do",
        "  if [ \"$1\" = \"-o\" ]; then out=\"$2\"; fi",
        "  shift",
        "done",
        "echo axel > \"$out\""
    ), script)
    Sys.chmod(script, "0755")
    withr::local_path(bin, action = "prefix", .local_envir = env)
    log
}

test_that("axel builds its command line from the arguments", {
    skip_on_os("windows")
    log <- ext_fake_axel()
    out_dir <- file.path(unit_tempdir(), "sub")
    expect_message(
        out <- MungeSumstats:::axel(input_url = "https://example.org/f.vcf.gz",
                                    output_path = out_dir, nThread = 3),
        "Downloading with axel")
    expect_identical(out, file.path(out_dir, "f.vcf.gz"))
    expect_identical(readLines(out), "axel")
    args <- strsplit(trimws(readLines(log)), " +")[[1]]
    expect_identical(args, c("https://example.org/f.vcf.gz", "-n", "3",
                             "--insecure", "--no-clobber", "-o", out, "-q"))
    # force_overwrite removes the old file and drops --no-clobber
    unlink(log)
    # suppressWarnings: master passes showWarnings to file.remove(), which
    # warns "cannot remove file 'FALSE'" (bug folder axel-file-remove-warning)
    msgs <- testthat::capture_messages(suppressWarnings(MungeSumstats:::axel(
        input_url = "https://example.org/f.vcf.gz", output_path = out_dir,
        force_overwrite = TRUE, quiet = FALSE, check_certificates = TRUE)))
    expect_true(any(grepl("Overwriting pre-existing file", msgs)))
    args <- strsplit(trimws(readLines(log)), " +")[[1]]
    expect_identical(args, c("https://example.org/f.vcf.gz", "-n", "1",
                             "-o", out))
})

test_that("downloader uses axel when it is on the PATH", {
    skip_on_os("windows")
    log <- ext_fake_axel()
    out_dir <- unit_tempdir()
    out <- suppressMessages(MungeSumstats:::downloader(
        input_url = "https://example.org/g.vcf.gz", output_path = out_dir,
        download_method = "axel", nThread = 2))
    expect_identical(out, file.path(out_dir, "g.vcf.gz"))
    expect_identical(readLines(out), "axel")
    expect_match(readLines(log), "-n 2", fixed = TRUE)
})

test_that("list_sumstats lists munged files outside logs folders", {
    d <- unit_tempdir()
    for (f in c("ida/ida.tsv.gz", "idb/idb.tsv.gz", "idb/logs/drop.tsv.gz",
                "idc/notes.txt")) {
        dir.create(file.path(d, dirname(f)), recursive = TRUE,
                   showWarnings = FALSE)
        file.create(file.path(d, f))
    }
    expect_message(res <- MungeSumstats::list_sumstats(save_dir = d),
                   "2 file\\(s\\) found")
    res <- res[order(names(res))]
    expect_identical(res, c(ida = file.path(d, "ida", "ida.tsv.gz"),
                            idb = file.path(d, "idb", "idb.tsv.gz")))
    by_dir <- MungeSumstats::list_sumstats(save_dir = d, ids_from_file = FALSE,
                                           verbose = FALSE)
    expect_identical(sort(names(by_dir)), c("ida", "idb"))
    txt <- MungeSumstats::list_sumstats(save_dir = d, pattern = "\\.txt$",
                                        verbose = FALSE)
    expect_identical(unname(txt), file.path(d, "idc", "notes.txt"))
})

test_that("parse_genome_build reads the inferred build from log lines", {
    l <- c("Checking SNP RSIDs.", "Inferred genome build: GRCh38",
           "Inferred genome build: GRCh37")
    expect_identical(MungeSumstats:::parse_genome_build(l), "GRCh38")
    expect_identical(MungeSumstats:::parse_genome_build("nothing here"), NA)
})

test_that("register_cores registers a BiocParallel backend", {
    old <- BiocParallel::registered()[[1]]
    on.exit(BiocParallel::register(old), add = TRUE)
    MungeSumstats:::register_cores(workers = 2, progressbar = FALSE)
    p <- BiocParallel::registered()[[1]]
    if (.Platform$OS.type == "windows") {
        expect_s4_class(p, "SnowParam")
    } else {
        expect_s4_class(p, "MulticoreParam")
    }
    expect_identical(BiocParallel::bpnworkers(p), 2L)
    expect_false(BiocParallel::bpprogressbar(p))
})
