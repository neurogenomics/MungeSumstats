#' Build the dbSNP store that speeds up reference checks
#'
#' Builds, once, flat files from an installed SNPlocs package that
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
#' @param dbSNP dbSNP version, as a number or a string (e.g. 155 or "155").
#' @param ref_genome Genome build, "GRCh37" or "GRCh38".
#' @param store_dir Directory to hold stores; see Details.
#' @param overwrite Rebuild a store that already exists.
#' @param verbose Print progress messages.
#' @param threads Number of threads the build may use (default 1).
#' @return The store's directory, invisibly.
#' @examples
#' \dontrun{
#' prebuild_tables("155", "GRCh37")
#' }
#' @export
prebuild_tables <- function(dbSNP,
                            ref_genome = "GRCh37",
                            store_dir = NULL,
                            overwrite = FALSE,
                            verbose = TRUE,
                            threads = 1L) {
    if (!dbsnp_store_supported())
        stop("prebuild_tables: the dbSNP store is used on Linux and macOS ",
             "only; on Windows format_sumstats reads the SNPlocs package ",
             "directly.", call. = FALSE)
    if (length(dbSNP) != 1L || is.na(suppressWarnings(as.integer(dbSNP))))
        stop("prebuild_tables: `dbSNP` must be one dbSNP version, ",
             "e.g. 155.", call. = FALSE)
    if (length(threads) != 1L || is.na(suppressWarnings(as.integer(threads))) ||
        as.integer(threads) < 1L)
        stop("prebuild_tables: `threads` must be one whole number of at ",
             "least 1.", call. = FALSE)
    old_threads <- data.table::setDTthreads(as.integer(threads))
    on.exit(data.table::setDTthreads(old_threads), add = TRUE)
    ref <- toupper(ref_genome)
    if (length(ref) != 1L || !ref %in% c("GRCH37", "GRCH38"))
        stop("`ref_genome` must be 'GRCh37' or 'GRCh38'.", call. = FALSE)
    pkgname <- sprintf("SNPlocs.Hsapiens.dbSNP%d.GRCh%s",
                       as.integer(dbSNP), if (ref == "GRCH37") "37" else "38")
    if (!requireNamespace(pkgname, quietly = TRUE))
        stop("prebuild_tables: Bioconductor package '", pkgname, "' is not ",
             "installed; install it to build the store for dbSNP ",
             as.integer(dbSNP), " on ", ref_genome, ".", call. = FALSE)
    x <- suppressMessages(load_snp_loc_data(ref_genome = ref,
                                            dbSNP = as.integer(dbSNP)))
    version <- as.character(utils::packageVersion(pkgname))
    root <- dbsnp_store_root(store_dir)
    dir <- dbsnp_store_path(root, pkgname, version)
    if (!overwrite && !is.null(dbsnp_store_open(dir, x@snp_table, pkgname,
                                                version))) {
        if (verbose) message("The dbSNP store for ", pkgname, " ", version,
                             " exists: ", dir)
        return(invisible(dir))
    }
    parent <- dirname(dir)
    dir.create(parent, recursive = TRUE, showWarnings = FALSE)
    tmp <- tempfile(paste0(basename(dir), ".build-"), tmpdir = parent)
    dir.create(tmp)
    done <- FALSE
    on.exit(if (!done) unlink(tmp, recursive = TRUE), add = TRUE)
    if (verbose) message("Building the dbSNP store for ", pkgname, " ",
                         version, " in ", dir)
    dbsnp_store_write(x, tmp, pkgname, version, verbose = verbose)
    if (dir.exists(dir)) unlink(dir, recursive = TRUE)
    if (!file.rename(tmp, dir))
        stop("prebuild_tables: cannot move the store into ", dir,
             call. = FALSE)
    done <- TRUE
    if (is.null(dbsnp_store_open(dir, x@snp_table, pkgname, version)))
        stop("prebuild_tables: the store written to ", dir,
             " does not open", call. = FALSE)
    if (verbose) message("Done: ", dir)
    invisible(dir)
}
