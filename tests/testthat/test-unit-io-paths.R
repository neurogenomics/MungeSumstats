# Unit tests for the output path helpers: supported_suffixes,
# check_save_path, get_unique_name_log_file, messager and message_parallel.
# None of these needs a reference package.

io_all_suffixes <- c(
    ".tsv", ".txt", ".csv",
    ".tsv.gz", ".txt.gz", ".csv.gz",
    ".tsv.bgz", ".txt.bgz", ".csv.bgz",
    ".vcf",
    ".vcf.gz", ".vcf.bgz", ".vcf.tsv", ".vcf.tsv.gz", ".vcf.tsv.bgz"
)

io_check_save_path <- function(save_path, log_folder, ...) {
    suppressMessages(MungeSumstats:::check_save_path(
        save_path = save_path,
        log_folder = log_folder,
        log_folder_ind = FALSE,
        tabix_index = FALSE,
        ...
    ))
}

test_that("supported_suffixes lists every suffix in a fixed order", {
    ss <- MungeSumstats:::supported_suffixes
    expect_identical(ss(), io_all_suffixes)
    expect_identical(ss(tabular_compressed = FALSE, vcf = FALSE,
                        vcf_compressed = FALSE),
                     c(".tsv", ".txt", ".csv"))
    expect_identical(ss(tabular = FALSE, vcf = FALSE, vcf_compressed = FALSE),
                     c(".tsv.gz", ".txt.gz", ".csv.gz",
                       ".tsv.bgz", ".txt.bgz", ".csv.bgz"))
    expect_identical(ss(tabular = FALSE, tabular_compressed = FALSE),
                     c(".vcf", ".vcf.gz", ".vcf.bgz", ".vcf.tsv",
                       ".vcf.tsv.gz", ".vcf.tsv.bgz"))
    expect_identical(ss(vcf = FALSE, vcf_compressed = FALSE),
                     io_all_suffixes[1:9])
    expect_null(ss(FALSE, FALSE, FALSE, FALSE))
})

test_that("check_save_path keeps each tabular suffix and picks its separator", {
    d <- unit_tempdir()
    tabular <- io_all_suffixes[1:9]
    for (sfx in tabular) {
        p <- file.path(d, paste0("out", sfx))
        res <- io_check_save_path(p, log_folder = file.path(d, "logs"))
        expect_identical(names(res),
                         c("save_path", "file_type", "sep", "log_folder",
                           "extension"))
        expect_identical(res$save_path, p)
        expect_identical(res$file_type, sfx)
        expect_identical(res$extension, sfx)
        expect_identical(res$sep, if (startsWith(sfx, ".csv")) "," else "\t")
        expect_identical(res$log_folder, file.path(d, "logs"))
    }
    # The log folder is created.
    expect_true(dir.exists(file.path(d, "logs")))
})

test_that("check_save_path matches the suffix whatever its case", {
    d <- unit_tempdir()
    p <- file.path(d, "OUT.CSV.GZ")
    res <- io_check_save_path(p, log_folder = d)
    expect_identical(res$save_path, p)
    expect_identical(res$file_type, ".csv.gz")
    expect_identical(res$sep, ",")
})

test_that("check_save_path switches a VCF suffix to .tsv.gz when write_vcf is FALSE", {
    d <- unit_tempdir()
    for (sfx in io_all_suffixes[10:15]) {
        p <- file.path(d, paste0("out", sfx))
        expect_message(
            res <- MungeSumstats:::check_save_path(
                save_path = p, log_folder = d, log_folder_ind = FALSE,
                tabix_index = FALSE, write_vcf = FALSE),
            "save_path suggests VCF output but write_vcf=FALSE"
        )
        expect_identical(res$save_path, file.path(d, "out.tsv.gz"))
        expect_identical(res$file_type, ".tsv")
        expect_identical(res$extension, ".tsv.gz")
        expect_identical(res$sep, "\t")
    }
})

test_that("check_save_path writes VCF to .vcf.bgz when write_vcf is TRUE", {
    d <- unit_tempdir()
    res <- io_check_save_path(file.path(d, "out.tsv.gz"), log_folder = d,
                              write_vcf = TRUE)
    expect_identical(res$save_path, file.path(d, "out.vcf.bgz"))
    expect_identical(res$file_type, "vcf")
    expect_identical(res$sep, "\t")
    # The log extension still comes from the suffix that was given.
    expect_identical(res$extension, ".tsv.gz")

    res <- io_check_save_path(file.path(d, "out.vcf.gz"), log_folder = d,
                              write_vcf = TRUE)
    expect_identical(res$save_path, file.path(d, "out.vcf.bgz"))
    expect_identical(res$extension, ".vcf.gz")
})

test_that("check_save_path rewrites only the file suffix, not a directory name", {
    d <- unit_tempdir()
    sub_dir <- file.path(d, "run.tsv")
    res <- io_check_save_path(file.path(sub_dir, "out.vcf"), log_folder = d)
    expect_identical(res$save_path, file.path(sub_dir, "out.tsv.gz"))
    expect_true(dir.exists(sub_dir))
})

test_that("check_save_path rejects an unknown suffix", {
    d <- unit_tempdir()
    expect_error(
        io_check_save_path(file.path(d, "out.xlsx"), log_folder = d),
        "save_path file format not recognized"
    )
})

test_that("check_save_path moves to .bgz when tabix_index is TRUE", {
    d <- unit_tempdir()
    expect_message(
        res <- MungeSumstats:::check_save_path(
            save_path = file.path(d, "out.tsv.gz"), log_folder = d,
            log_folder_ind = FALSE, tabix_index = TRUE),
        "Switching output to tabix-indexed format"
    )
    expect_identical(res$save_path, file.path(d, "out.tsv.bgz"))
    expect_identical(res$extension, ".tsv.bgz")
    expect_identical(res$sep, "\t")

    res <- suppressMessages(MungeSumstats:::check_save_path(
        save_path = file.path(d, "out.csv"), log_folder = d,
        log_folder_ind = FALSE, tabix_index = TRUE))
    expect_identical(res$save_path, file.path(d, "out.csv.bgz"))
    expect_identical(res$extension, ".csv.bgz")
    expect_identical(res$sep, ",")
})

test_that("check_save_path expands ./ and creates missing folders", {
    d <- unit_tempdir()
    withr::local_dir(d)
    res <- io_check_save_path("./a/b/out.tsv", log_folder = "./logs")
    expect_identical(res$save_path, paste0(getwd(), "/a/b/out.tsv"))
    expect_identical(res$log_folder, paste0(getwd(), "/logs"))
    expect_true(dir.exists(file.path(d, "a", "b")))
    expect_true(dir.exists(file.path(d, "logs")))
})

test_that("check_save_path notes tempdir() use and stops on a bad log_folder_ind", {
    expect_message(
        MungeSumstats:::check_save_path(
            save_path = tempfile(fileext = ".tsv"), log_folder = tempdir(),
            log_folder_ind = TRUE, tabix_index = FALSE),
        "Formatted results will be saved to `tempdir\\(\\)` by default"
    )
    expect_message(
        MungeSumstats:::check_save_path(
            save_path = tempfile(fileext = ".tsv"), log_folder = tempdir(),
            log_folder_ind = TRUE, tabix_index = FALSE),
        "Log results will be saved to `tempdir\\(\\)` by default"
    )
    expect_silent(
        MungeSumstats:::check_save_path(
            save_path = tempfile(fileext = ".tsv"), log_folder = tempdir(),
            log_folder_ind = TRUE, tabix_index = FALSE, verbose = FALSE)
    )
    expect_error(
        MungeSumstats:::check_save_path(
            save_path = tempfile(fileext = ".tsv"), log_folder = tempdir(),
            log_folder_ind = "yes", tabix_index = FALSE),
        "log_folder_ind must be either TRUE or FALSE"
    )
})

test_that("get_unique_name_log_file appends the first free number", {
    f <- MungeSumstats:::get_unique_name_log_file
    expect_identical(f("missing_data", list()), "missing_data")
    expect_identical(f("missing_data", list(other = "x")), "missing_data")
    expect_identical(f("missing_data", list(missing_data = "x")),
                     "missing_data_2")
    expect_identical(
        f("missing_data", list(missing_data = "x", missing_data_2 = "y")),
        "missing_data_3")
    expect_identical(
        f("missing_data", list(missing_data = "x", missing_data_3 = "y")),
        "missing_data_2")
})

test_that("messager pastes its arguments with spaces and obeys v", {
    expect_message(MungeSumstats:::messager("a", 1, "b"), "^a 1 b\n$")
    expect_silent(MungeSumstats:::messager("a", v = FALSE))
    expect_null(suppressMessages(MungeSumstats:::messager("a")))
})

test_that("message_parallel echoes through the shell and returns its status", {
    skip_on_os("windows")
    # Only the exit status can be checked: system() writes the echo to the
    # process's stdout, which no R connection captures.
    out <- MungeSumstats:::message_parallel("io", "-", 3)
    expect_identical(out, 0L)
})
