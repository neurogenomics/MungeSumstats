# The dbSNP store: flat files made by prebuild_tables() from an installed
# SNPlocs package, read by snps_by_id() and snps_by_overlaps() in place of the
# SNPlocs package's own files when a store for that package and version
# exists. Each file has one value per row of the package's table, in its row
# order, so a store gives back exactly what the package gives:
#   pos.i32        position (int32), the table's "pos" column
#   alleles.u8     allele code (one byte), the table's "alleles" column
#   rs_by_row.i32  rs number (unsigned 32-bit, 0..4294967295), the rowid
#                  tables concatenated in the order BSgenome numbers rows by
#                  (ls(sorted = TRUE)); below 2^31 the bytes are those of an
#                  int32
#   rs_map.i32     direct-address map: entry r holds the 1-based row whose rs
#                  number is r, 0 where there is none (so at most 2^32
#                  entries, 16 GiB)
#   batchsizes.i32 the table's batch sizes, to check the store against it
#   manifest.dcf   package, version, rows, rowid tables, the rows each
#                  sequence spans and whether positions are sorted within
#                  each sequence, written last
# The rs numbers the store holds reach 4294967295 (2^32 - 1); a package with
# a larger rs number, a negative or non-whole one, or 2^31 - 1 rows or more
# makes prebuild_tables() stop with a message and leave no store.
# All files are native-endian. The store is read by mapping the files into
# memory (POSIX mmap), so it is used on Linux and macOS only; on Windows, or
# without a store, or with one that does not match the package in use, the
# SNPlocs package is read as before, with the same results.

#' @useDynLib MungeSumstats, .registration = TRUE
NULL

store_format_version <- "2"

# The largest rs number the store holds (rs_by_row is unsigned 32-bit).
store_max_rs <- 4294967295

# The directory holding stores: option MungeSumstats.store_dir, then the
# environment variable MUNGESUMSTATS_STORE_DIR, then the user's cache.
dbsnp_store_root <- function(store_dir = NULL) {
    if (!is.null(store_dir) && nzchar(store_dir)) return(store_dir)
    opt <- getOption("MungeSumstats.store_dir")
    if (!is.null(opt) && nzchar(opt)) return(opt)
    env <- Sys.getenv("MUNGESUMSTATS_STORE_DIR", "")
    if (nzchar(env)) return(env)
    tools::R_user_dir("MungeSumstats", which = "cache")
}

# The store directory of one SNPlocs package version.
dbsnp_store_path <- function(root, pkgname, version) {
    file.path(root, "dbsnp", paste0(pkgname, "_", version))
}

dbsnp_store_supported <- function() {
    .Platform$OS.type != "windows"
}

dbsnp_store_files <- c(pos = "pos.i32", alleles = "alleles.u8",
                       rs_by_row = "rs_by_row.i32", rs_map = "rs_map.i32",
                       batchsizes = "batchsizes.i32")

# The store for the SNPlocs object 'x', or NULL when there is none to use:
# not Linux or macOS, not a SNPlocs package's object, no store for its
# package and version, or a store whose manifest or files do not match it.
dbsnp_store_for <- function(x) {
    if (!dbsnp_store_supported() || !methods::is(x, "ODLT_SNPlocs"))
        return(NULL)
    tryCatch({
        pkgname <- x@data_pkgname
        version <- as.character(utils::packageVersion(pkgname))
        dir <- dbsnp_store_path(dbsnp_store_root(), pkgname, version)
        dbsnp_store_open(dir, x@snp_table, pkgname, version)
    }, error = function(e) NULL)
}

# Open the store in 'dir' if it was built from 'odlt' (package 'pkgname'
# version 'version'); NULL otherwise.
dbsnp_store_open <- function(dir, odlt, pkgname, version) {
    manifest_path <- file.path(dir, "manifest.dcf")
    if (!file.exists(manifest_path)) return(NULL)
    m <- read.dcf(manifest_path, all = TRUE)
    if (nrow(m) != 1L) return(NULL)
    m <- as.list(m[1L, ])
    nrows <- as.numeric(nrow(odlt))
    paths <- stats::setNames(file.path(dir, dbsnp_store_files),
                             names(dbsnp_store_files))
    sizes <- stats::setNames(file.size(paths), names(paths))
    bs <- BSgenome::batchsizes(odlt)
    ok <- identical(m$format, store_format_version) &&
        identical(m$package, pkgname) && identical(m$version, version) &&
        identical(m$endian, .Platform$endian) &&
        identical(as.numeric(m$rows), nrows) &&
        m$rowids_type %in% c("integer", "double") &&
        !anyNA(sizes) &&
        sizes[["pos"]] == 4 * nrows && sizes[["alleles"]] == nrows &&
        sizes[["rs_by_row"]] == 4 * nrows &&
        sizes[["rs_map"]] == 4 * as.numeric(m$map_entries) &&
        sizes[["batchsizes"]] == 4 * length(bs)
    if (!isTRUE(ok)) return(NULL)
    stored_bs <- readBin(paths[["batchsizes"]], "integer", n = length(bs),
                         size = 4L)
    if (!identical(stored_bs, as.integer(bs))) return(NULL)
    # the rows of each sequence, for the lookup by position: only when the
    # builder found the positions sorted within each sequence and the runs
    # it recorded are the table's
    seq_runs <- NULL
    runs <- dbsnp_seq_runs(odlt)
    if (identical(m$pos_sorted, "yes") && !is.null(runs) &&
        identical(m$seq_names, paste(runs$name, collapse = ",")) &&
        identical(m$seq_first, paste(sprintf("%.0f", runs$first),
                                     collapse = ",")) &&
        identical(m$seq_last, paste(sprintf("%.0f", runs$last),
                                    collapse = ",")))
        seq_runs <- runs
    list(dir = dir, paths = as.list(paths), rows = nrows,
         rowids_type = m$rowids_type, seq_runs = seq_runs)
}

# The 1-based first and last row of each sequence of the table 'odlt', from
# its spatial index (one sequence per batch), as a data.frame (name, first,
# last); NULL when a sequence's batches are not contiguous.
dbsnp_seq_runs <- function(odlt) {
    si <- BSgenome::spatialIndex(odlt)
    if (is.null(si)) return(NULL)
    sn <- as.character(GenomeInfoDb::seqnames(si))
    bs <- as.numeric(BSgenome::batchsizes(odlt))
    if (length(sn) == 0L || length(sn) != length(bs)) return(NULL)
    r <- rle(sn)
    if (anyDuplicated(r$values)) return(NULL)
    last_batch <- cumsum(r$lengths)
    ends <- cumsum(bs)
    last <- ends[last_batch]
    first <- c(0, last[-length(last)]) + 1
    data.frame(name = r$values, first = first, last = last,
               stringsAsFactors = FALSE)
}

# 1-based rows of the rs numbers 'ids' (as BSgenome's ids2rowids gives them),
# NA where the store has none.
dbsnp_store_rows <- function(store, ids) {
    .Call(C_store_rs_to_row, store$paths$rs_map, ids)
}

dbsnp_store_pos <- function(store, rows) {
    .Call(C_store_int32_at, store$paths$pos, rows)
}

dbsnp_store_alleles <- function(store, rows) {
    .Call(C_store_byte_at, store$paths$alleles, rows)
}

# The rsIDs of 'rows', of the type BSgenome's extract_rowids returns for the
# package's rowid tables.
dbsnp_store_rowids <- function(store, rows) {
    .Call(C_store_uint32_at, store$paths$rs_by_row, rows,
          identical(store$rowids_type, "double"))
}

# The 1-based rows, ascending, of the SNPs that overlap 'ranges', as
# which(overlapsAny(<the table's GPos>, ranges)) numbers them, found by binary
# search in the store's positions; NULL when the store cannot answer for
# these ranges (positions not sorted, a strand other than "*", a range of
# width 0, a sequence name not in 'x_seqinfo', or a range outside 1..length
# on a circular sequence), and the caller then reads the table.
dbsnp_store_overlap_rows <- function(store, ranges, x_seqinfo) {
    runs <- store$seq_runs
    if (is.null(runs) || length(ranges) == 0L) return(NULL)
    if (!all(S4Vectors::runValue(BiocGenerics::strand(ranges)) == "*"))
        return(NULL)
    starts <- BiocGenerics::start(ranges)
    ends <- BiocGenerics::end(ranges)
    if (any(ends < starts)) return(NULL)
    sn <- S4Vectors::decode(GenomeInfoDb::seqnames(ranges))
    sn <- as.character(sn)
    levels_x <- GenomeInfoDb::seqlevels(x_seqinfo)
    if (!all(sn %in% levels_x)) return(NULL)
    circ <- GenomeInfoDb::isCircular(x_seqinfo)
    circ <- names(circ)[is.na(circ) | circ]
    on_circ <- sn %in% circ
    if (any(on_circ)) {
        len <- GenomeInfoDb::seqlengths(x_seqinfo)[sn[on_circ]]
        if (anyNA(len) || any(starts[on_circ] < 1L) ||
            any(ends[on_circ] > len))
            return(NULL)
    }
    # a sequence of the seqinfo with no rows in the table: NA, no rows
    seq <- match(sn, runs$name)
    .Call(C_store_overlap_rows, store$paths$pos, as.numeric(runs$first),
          as.numeric(runs$last), as.integer(seq), as.integer(starts),
          as.integer(ends))
}

# Write the store of the SNPlocs object 'x' (package 'pkgname', version
# 'version') into 'dir', which must be new or empty. Stops without writing
# the manifest if the package's tables are not what the store can hold.
dbsnp_store_write <- function(x, dir, pkgname, version, verbose = TRUE) {
    odlt <- x@snp_table
    nrows <- as.numeric(nrow(odlt))
    if (!identical(colnames(odlt), c("pos", "alleles")))
        stop("prebuild_tables: unexpected columns in ", pkgname, ": ",
             paste(colnames(odlt), collapse = ", "), call. = FALSE)
    if (nrows >= .Machine$integer.max)
        stop("prebuild_tables: ", pkgname, " has more rows than the store ",
             "can index", call. = FALSE)
    bs <- BSgenome::batchsizes(odlt)
    if (sum(as.numeric(bs)) != nrows)
        stop("prebuild_tables: the batch sizes of ", pkgname,
             " do not add up to its rows", call. = FALSE)
    paths <- stats::setNames(file.path(dir, dbsnp_store_files),
                             names(dbsnp_store_files))
    msg <- function(...) if (verbose) message(...)

    ## pos and alleles, batch by batch in row order
    msg("Writing positions and alleles of ", format(nrows, big.mark = ","),
        " rows.")
    con_pos <- file(paths[["pos"]], "wb")
    con_all <- file(paths[["alleles"]], "wb")
    nbatch <- length(bs)
    written <- 0
    chunk <- 64L
    tryCatch({
        for (start in seq(1L, nbatch, by = chunk)) {
            b <- seq.int(start, min(nbatch, start + chunk - 1L))
            df <- BSgenome::getBatchesFromOnDiskLongTable(odlt, b,
                                                          with.rowids = FALSE)
            pos <- df[, "pos"]
            alleles <- df[, "alleles"]
            if (!is.integer(pos) || !is.raw(alleles) ||
                length(pos) != sum(bs[b]) || length(alleles) != length(pos))
                stop("prebuild_tables: unexpected pos or alleles in ",
                     pkgname, call. = FALSE)
            writeBin(pos, con_pos, size = 4L)
            writeBin(alleles, con_all)
            written <- written + length(pos)
        }
    }, finally = {
        close(con_pos)
        close(con_all)
    })
    if (written != nrows)
        stop("prebuild_tables: read ", written, " rows of ", pkgname,
             ", expected ", nrows, call. = FALSE)
    writeBin(as.integer(bs), paths[["batchsizes"]], size = 4L)

    ## the rowid tables, as BSgenome numbers rows by them
    msg("Writing rsIDs by row.")
    prefill_rowids_cache(odlt)
    env <- get_rowids_env_safe(odlt)
    keys <- ls(env, sorted = TRUE)
    if (length(keys) == 0L)
        stop("prebuild_tables: ", pkgname, " has no rsIDs", call. = FALSE)
    tables <- mget(keys, envir = env)
    if (sum(as.numeric(lengths(tables))) != nrows)
        stop("prebuild_tables: the rsIDs of ", pkgname,
             " do not match its rows", call. = FALSE)
    is_double <- vapply(tables, is.double, logical(1))
    if (!all(vapply(tables, is.numeric, logical(1))))
        stop("prebuild_tables: the rsIDs of ", pkgname, " are not numbers",
             call. = FALSE)
    max_rs <- max(vapply(tables, function(t) max(t), numeric(1)))
    min_rs <- min(vapply(tables, function(t) min(t), numeric(1)))
    if (is.na(max_rs) || is.na(min_rs) || min_rs < 0 ||
        max_rs > store_max_rs)
        stop("prebuild_tables: the rsIDs of ", pkgname, " are outside ",
             "0..", format(store_max_rs, scientific = FALSE),
             ", which the store cannot hold", call. = FALSE)
    # unsigned 32-bit; refuses a non-whole number
    n <- .Call(C_store_write_u32, paths[["rs_by_row"]], unname(tables))
    if (n != nrows)
        stop("prebuild_tables: wrote ", n, " rsIDs, expected ", nrows,
             call. = FALSE)

    ## rs -> row; refuses non-whole numbers and an rs number on two rows
    msg("Writing the rsID index.")
    map_entries <- max_rs + 1
    n <- .Call(C_store_build_map, paths[["rs_map"]], unname(tables),
               map_entries)
    if (n != nrows)
        stop("prebuild_tables: indexed ", n, " rows, expected ", nrows,
             call. = FALSE)

    ## the rows of each sequence, and whether positions ascend within each
    runs <- dbsnp_seq_runs(odlt)
    pos_sorted <- !is.null(runs) &&
        isTRUE(.Call(C_store_pos_sorted, paths[["pos"]],
                     as.numeric(runs$first), as.numeric(runs$last)))
    if (is.null(runs)) runs <- data.frame(name = character(0),
                                          first = numeric(0),
                                          last = numeric(0))

    write.dcf(data.frame(
        format = store_format_version, package = pkgname, version = version,
        endian = .Platform$endian, rows = format(nrows, scientific = FALSE),
        batches = length(bs),
        rowids_type = if (any(is_double)) "double" else "integer",
        rowid_tables = paste(keys, collapse = ","),
        map_entries = format(map_entries, scientific = FALSE),
        pos_sorted = if (pos_sorted) "yes" else "no",
        seq_names = paste(runs$name, collapse = ","),
        seq_first = paste(sprintf("%.0f", runs$first),
                          collapse = ","),
        seq_last = paste(sprintf("%.0f", runs$last),
                         collapse = ","),
        built = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
        stringsAsFactors = FALSE),
        file = file.path(dir, "manifest.dcf"))
    invisible(dir)
}

get_rowids_env_safe <- function(odlt) {
    f <- get0("get_rowids_env", envir = asNamespace("BSgenome"),
              mode = "function", inherits = FALSE)
    if (is.null(f)) stop("prebuild_tables: this BSgenome version is not ",
                         "supported", call. = FALSE)
    f(odlt)
}
