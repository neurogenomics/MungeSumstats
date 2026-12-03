#' Build the dbSNP store that speeds up reference checks
#'
#' Builds, once, flat files from an installed SNPlocs package (or from
#' NCBI's dbSNP VCF, see below) that
#' \code{format_sumstats} then reads in place of the package's own files when
#' it looks SNPs up by rsID or position. The results are the same with or
#' without a store; with one, each lookup reads only the rows it needs instead
#' of loading every rsID in dbSNP into memory. \code{format_sumstats} uses a
#' store whenever one exists for the SNPlocs package and version in use, and
#' never builds one itself.
#'
#' The store is used on Linux and macOS (it is read by mapping its files into
#' memory); on Windows \code{format_sumstats} reads the SNPlocs package as
#' before, and \code{prebuild_tables} stops.
#'
#' The store is written under \code{store_dir}, which defaults to the option
#' \code{MungeSumstats.store_dir}, then the environment variable
#' \code{MUNGESUMSTATS_STORE_DIR}, then
#' \code{tools::R_user_dir("MungeSumstats", "cache")}; \code{format_sumstats}
#' looks for stores in the same place. For dbSNP 155 on GRCh37 it takes about
#' 13 GB of disk, for dbSNP 157 about 15 GB. The store holds rs numbers up to
#' 4294967295 (2^32 - 1); a SNPlocs package with a larger one makes
#' \code{prebuild_tables} stop without writing a store.
#'
#' The build runs on one thread unless \code{threads} asks for more: it sets
#' data.table's thread count to \code{threads} for its duration and starts no
#' other thread pool.
#'
#' The store is built in a temporary directory beside its final place
#' (\code{<name>.build-*}) and moved there when complete, so a build that
#' fails or is stopped never leaves a store that looks complete. A build
#' killed outright (out of memory, a scheduler's time limit) cannot remove
#' its temporary directory; the next \code{prebuild_tables} call for the same
#' store directory removes such directories once the process that made them
#' is no longer running (or, for one with no record of its process, after a
#' day).
#'
#' When \code{format_sumstats} finds a store it checks the manifest, the size
#' of every file and a few rows of each, and stops with an error naming the
#' store if those rows are wrong; while it reads the store it also stops on
#' an rsID index that points past the last row or an allele code that is not
#' an IUPAC code. Other damage (a position, or an allele code or rsID changed
#' to another valid value) is not detected: if a store may have been damaged,
#' rebuild it with \code{overwrite = TRUE}.
#'
#' \strong{From NCBI.} For a dbSNP release whose SNPlocs package is not
#' installed (or with \code{source = "ncbi"}), \code{prebuild_tables}
#' downloads that release's VCF for the genome build from NCBI,
#' \code{https://ftp.ncbi.nih.gov/snp/archive/b<dbSNP>/VCF/GCF_000001405.<n>.gz}
#' (\code{n} is 25 for GRCh37; for GRCh38 the highest assembly version in
#' that directory, e.g. 39 or 40), or from \code{latest_release/VCF/} when the
#' release is NCBI's latest and not yet in the archive, and builds the store
#' from it. The download goes to \code{download_dir}, resumes when a partial
#' file is there, and is checked against NCBI's md5 sum when NCBI publishes
#' one; otherwise against the server's size, and the gzip stream's integrity
#' is checked while the file is read. The files are large (about 23 GB for
#' dbSNP 155 on GRCh37) and the build reads every line (about 1.1 billion), on
#' one thread. The store keeps what a SNPlocs package keeps:
#' single-nucleotide variants with an rs ID on chromosomes 1-22, X, Y and MT,
#' with the reference and alternative bases as one IUPAC code; an rs number
#' on several rows keeps its last (so an rs of the pseudoautosomal regions,
#' listed on X and on Y, is kept on Y, as in the SNPlocs packages). It also holds the rows as a SNPlocs-style
#' table, so that \code{format_sumstats(dbSNP = <that release>)} works with
#' no SNPlocs package installed. SNPlocs packages are made from dbSNP's JSON
#' files rather than the VCF, so for a release that has both, a few rows can
#' differ. Give \code{vcf} to build from a file already on disk (nothing is
#' downloaded). Nothing is downloaded except by a call to
#' \code{prebuild_tables}; \code{format_sumstats} downloads and builds
#' nothing.
#' @param dbSNP dbSNP version, a whole number given as a number or a string
#' (e.g. 155 or "155").
#' @param ref_genome Genome build, "GRCh37" or "GRCh38".
#' @param store_dir Directory to hold stores; see Details. A relative path is
#' taken from the working directory.
#' @param overwrite Rebuild a store that already exists.
#' @param verbose Print progress messages.
#' @param threads Number of threads the build may use (default 1). The
#' build from NCBI reads its file on one thread whatever this is.
#' @param source Where to build from: \code{"auto"} (the default) uses the
#' installed SNPlocs package for \code{dbSNP} and \code{ref_genome}, or NCBI
#' when none is installed; \code{"snplocs"} only the SNPlocs package;
#' \code{"ncbi"} only NCBI's VCF (or \code{vcf}), even when the SNPlocs
#' package is installed, as a separate store (filed under the version
#' \code{"ncbi"}), so that both can be compared.
#' @param vcf Path of NCBI's dbSNP VCF for \code{dbSNP} and \code{ref_genome}
#' (gzip, bgzip or plain), already on disk; implies \code{source = "ncbi"}
#' and downloads nothing.
#' @param download_dir Directory to download NCBI's VCF into; by default
#' \code{ncbi/b<dbSNP>} under \code{store_dir}'s directory of stores.
#' @return The store's directory, invisibly.
#' @examples
#' \dontrun{
#' prebuild_tables("155", "GRCh37")
#' # a release with no SNPlocs package: downloaded from NCBI
#' prebuild_tables("157", "GRCh38")
#' # from a VCF already downloaded
#' prebuild_tables(155, "GRCh37", vcf = "GCF_000001405.25.gz")
#' }
#' @export
prebuild_tables <- function(dbSNP,
                            ref_genome = "GRCh37",
                            store_dir = NULL,
                            overwrite = FALSE,
                            verbose = TRUE,
                            threads = 1L,
                            source = c("auto", "snplocs", "ncbi"),
                            vcf = NULL,
                            download_dir = NULL) {
    if (!dbsnp_store_supported())
        stop("prebuild_tables: the dbSNP store is used on Linux and macOS ",
             "only; on Windows format_sumstats reads the SNPlocs package ",
             "directly.", call. = FALSE)
    whole <- function(v) {
        n <- if (is.numeric(v) || is.character(v))
            suppressWarnings(as.numeric(v)) else NA_real_
        length(v) == 1L && !is.na(n) && is.finite(n) && n == trunc(n)
    }
    if (!whole(dbSNP) || as.numeric(dbSNP) < 1 ||
        as.numeric(dbSNP) > .Machine$integer.max)
        stop("prebuild_tables: `dbSNP` must be one dbSNP version, ",
             "a whole number such as 155 or \"155\".", call. = FALSE)
    if (!whole(threads) || as.numeric(threads) < 1 ||
        as.numeric(threads) > .Machine$integer.max)
        stop("prebuild_tables: `threads` must be one whole number of at ",
             "least 1.", call. = FALSE)
    for (a in c("overwrite", "verbose")) {
        v <- get(a)
        if (!is.logical(v) || length(v) != 1L || is.na(v))
            stop("prebuild_tables: `", a, "` must be TRUE or FALSE.",
                 call. = FALSE)
    }
    if (!is.character(ref_genome) || length(ref_genome) != 1L ||
        !toupper(ref_genome) %in% c("GRCH37", "GRCH38"))
        stop("`ref_genome` must be 'GRCh37' or 'GRCh38'.", call. = FALSE)
    source <- match.arg(source)
    if (!is.null(vcf) && (!is.character(vcf) || length(vcf) != 1L ||
                          is.na(vcf) || !nzchar(vcf)))
        stop("prebuild_tables: `vcf` must be one file path.", call. = FALSE)
    if (!is.null(download_dir) &&
        (!is.character(download_dir) || length(download_dir) != 1L ||
         is.na(download_dir) || !nzchar(download_dir)))
        stop("prebuild_tables: `download_dir` must be one directory path.",
             call. = FALSE)
    if (!is.null(vcf) && source == "snplocs")
        stop("prebuild_tables: `vcf` is NCBI's file; it cannot be used with ",
             "source = \"snplocs\".", call. = FALSE)
    ref <- toupper(ref_genome)
    dbSNP <- as.integer(as.numeric(dbSNP))
    root <- tryCatch(dbsnp_store_root(store_dir),
                     mss_store_dir_invalid = function(e)
                         stop("prebuild_tables: ", conditionMessage(e),
                              call. = FALSE))
    old_threads <- data.table::setDTthreads(as.integer(as.numeric(threads)))
    on.exit(data.table::setDTthreads(old_threads), add = TRUE)
    pkgname <- sprintf("SNPlocs.Hsapiens.dbSNP%d.GRCh%s",
                       dbSNP, if (ref == "GRCH37") "37" else "38")
    installed <- requireNamespace(pkgname, quietly = TRUE)
    if (source == "ncbi" || !is.null(vcf) || (source == "auto" && !installed))
        return(prebuild_tables_ncbi(dbSNP, ref, root, pkgname, vcf = vcf,
                                    download_dir = download_dir,
                                    overwrite = overwrite,
                                    verbose = verbose))
    if (!installed)
        stop("prebuild_tables: Bioconductor package '", pkgname, "' is not ",
             "installed; install it to build the store for dbSNP ",
             dbSNP, " on ", ref_genome, ", or use source = \"ncbi\".",
             call. = FALSE)
    x <- suppressMessages(load_snp_loc_data(ref_genome = ref,
                                            dbSNP = dbSNP))
    version <- as.character(utils::packageVersion(pkgname))
    dir <- dbsnp_store_path(root, pkgname, version)
    dbsnp_store_install(x, dir, pkgname, version, overwrite = overwrite,
                        verbose = verbose)
}

# Build the store of the SNPlocs object 'x' (package 'pkgname', version
# 'version') into 'dir' unless a store that opens is there already (or
# 'overwrite'): in a new directory beside it, moved into place when
# complete; an old store is moved aside first and then removed. Removes the
# build directories of earlier builds that were killed (stale_store_dirs).
dbsnp_store_install <- function(x, dir, pkgname, version, overwrite = FALSE,
                                verbose = TRUE) {
    if (!overwrite) {
        have <- tryCatch(dbsnp_store_open(dir, x@snp_table, pkgname, version),
                         mss_store_damaged = function(e) {
                             if (verbose) message(conditionMessage(e))
                             NULL
                         })
        if (!is.null(have)) {
            if (verbose) message("The dbSNP store for ", pkgname, " ",
                                 version, " exists: ", dir)
            return(invisible(dir))
        }
    }
    parent <- dirname(dir)
    dir.create(parent, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(parent) || file.access(parent, 2L) != 0L)
        stop("prebuild_tables: cannot write to ", parent, "; give a ",
             "`store_dir` you can write to.", call. = FALSE)
    for (d in stale_store_dirs(dir)) {
        if (verbose) message("Removing ", d, ", left by an earlier build.")
        unlink(d, recursive = TRUE)
    }
    tmp <- tempfile(paste0(basename(dir), ".build-"), tmpdir = parent)
    if (!dir.create(tmp))
        stop("prebuild_tables: cannot create ", tmp, call. = FALSE)
    done <- FALSE
    on.exit(if (!done) unlink(tmp, recursive = TRUE), add = TRUE)
    write.dcf(data.frame(host = Sys.info()[["nodename"]], pid = Sys.getpid(),
                         stringsAsFactors = FALSE),
              file.path(tmp, store_owner_file))
    if (verbose) message("Building the dbSNP store for ", pkgname, " ",
                         version, " in ", dir)
    dbsnp_store_write(x, tmp, pkgname, version, verbose = verbose)
    unlink(file.path(tmp, store_owner_file))
    # replace an old store with two renames, so that a reader finds either
    # store whole (one that opened the old store keeps its open files)
    old <- NULL
    if (dir.exists(dir)) {
        old <- tempfile(paste0(basename(dir), ".old-"), tmpdir = parent)
        if (!file.rename(dir, old))
            stop("prebuild_tables: cannot move the old store ", dir,
                 " aside", call. = FALSE)
    }
    if (!file.rename(tmp, dir)) {
        if (!is.null(old)) file.rename(old, dir)
        stop("prebuild_tables: cannot move the store into ", dir,
             call. = FALSE)
    }
    done <- TRUE
    if (!is.null(old)) unlink(old, recursive = TRUE)
    if (is.null(dbsnp_store_open(dir, x@snp_table, pkgname, version)))
        stop("prebuild_tables: the store written to ", dir,
             " does not open", call. = FALSE)
    if (verbose) message("Done: ", dir)
    invisible(dir)
}

# Written in a build directory while the build runs: the host and process.
store_owner_file <- "build-owner.dcf"

# The build (".build-*") and replaced (".old-*") directories beside the
# store directory 'dir' that no running build owns: a build directory whose
# owner file names this host and a process that is not running, or that has
# no owner file and is over a day old; every ".old-*" directory (a replaced
# store whose removal was cut short).
stale_store_dirs <- function(dir) {
    cand <- list.files(dirname(dir), full.names = TRUE, all.files = TRUE,
                       pattern = paste0("^", gsub("([.])", "\\\\\\1",
                                                  basename(dir)),
                                        "[.](build|old)-"))
    cand <- cand[dir.exists(cand)]
    host <- Sys.info()[["nodename"]]
    stale <- vapply(cand, function(d) {
        if (grepl("[.]old-[^/]*$", d)) return(TRUE)
        owner_path <- file.path(d, store_owner_file)
        if (!file.exists(owner_path)) {
            age <- difftime(Sys.time(), file.mtime(d), units = "days")
            return(isTRUE(age > 1))
        }
        owner <- tryCatch(read.dcf(owner_path), error = function(e) NULL)
        if (is.null(owner) || nrow(owner) != 1L ||
            !all(c("host", "pid") %in% colnames(owner)))
            return(FALSE)
        pid <- suppressWarnings(as.integer(owner[1L, "pid"]))
        identical(unname(owner[1L, "host"]), host) && !is.na(pid) &&
            !pid_running(pid)
    }, logical(1))
    unname(cand[stale])
}

# Whether process 'pid' runs on this host (Linux: /proc; macOS: ps).
pid_running <- function(pid) {
    if (dir.exists("/proc/self"))
        return(dir.exists(file.path("/proc", pid)))
    isTRUE(suppressWarnings(system2("ps", c("-p", pid), stdout = FALSE,
                                    stderr = FALSE)) == 0L)
}
