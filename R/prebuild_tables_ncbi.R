# Route 2 of prebuild_tables(): a dbSNP store built from NCBI's per-build
# dbSNP VCF, for a dbSNP release with no SNPlocs package installed (or when
# the caller asks for it with source = "ncbi").
#
# The store has the layout prebuild_tables() writes from a SNPlocs package
# (R/dbsnp_store.R) and the same reader maps it. Since no SNPlocs package
# describes its rows, the store also holds, in its subdirectory "odlt", the
# same rows as a SNPlocs-style OnDiskLongTable (BSgenome's format), from
# which load_snp_loc_data() makes the SNPlocs object format_sumstats() uses
# when the SNPlocs package for that release is not installed. The store's
# directory is <store_dir>/dbsnp/<SNPlocs package name>_ncbi.
#
# What is kept, as the SNPlocs packages keep it: single-nucleotide variants
# (REF one base and every ALT one base, or ALT "."), on chromosomes 1-22, X,
# Y and MT (the RefSeq accessions of the build; other contigs are skipped),
# with an rs number as ID. The allele code is the IUPAC code of the set of
# REF and ALT bases; an ALT N adds nothing, and a REF N gives the code N. Rows are ordered by sequence (1..22, X, Y, MT) and by
# position within a sequence, in the VCF's order at equal positions; each
# sequence is cut in batches of 200,000 rows. An rs number on several rows
# keeps its last row (so an rs of the pseudoautosomal regions, on X and on Y
# in the VCF, stays on Y, as in the SNPlocs packages). SNPlocs packages are made from dbSNP's RefSNP JSON,
# not the VCF, so a store from NCBI's VCF can differ from the SNPlocs
# package of the same release in a few rows.

# The sequences of the store, with their RefSeq accession, length and
# circularity, for "GRCH37" or "GRCH38".
ncbi_seq_table <- function(ref) {
    name <- c(as.character(seq_len(22L)), "X", "Y", "MT")
    if (ref == "GRCH37") {
        acc <- c("NC_000001.10", "NC_000002.11", "NC_000003.11",
                 "NC_000004.11", "NC_000005.9", "NC_000006.11",
                 "NC_000007.13", "NC_000008.10", "NC_000009.11",
                 "NC_000010.10", "NC_000011.9", "NC_000012.11",
                 "NC_000013.10", "NC_000014.8", "NC_000015.9",
                 "NC_000016.9", "NC_000017.10", "NC_000018.9",
                 "NC_000019.9", "NC_000020.10", "NC_000021.8",
                 "NC_000022.10", "NC_000023.10", "NC_000024.9",
                 "NC_012920.1")
        len <- c(249250621, 243199373, 198022430, 191154276, 180915260,
                 171115067, 159138663, 146364022, 141213431, 135534747,
                 135006516, 133851895, 115169878, 107349540, 102531392,
                 90354753, 81195210, 78077248, 59128983, 63025520,
                 48129895, 51304566, 155270560, 59373566, 16569)
    } else {
        acc <- c("NC_000001.11", "NC_000002.12", "NC_000003.12",
                 "NC_000004.12", "NC_000005.10", "NC_000006.12",
                 "NC_000007.14", "NC_000008.11", "NC_000009.12",
                 "NC_000010.11", "NC_000011.10", "NC_000012.12",
                 "NC_000013.11", "NC_000014.9", "NC_000015.10",
                 "NC_000016.10", "NC_000017.11", "NC_000018.10",
                 "NC_000019.10", "NC_000020.11", "NC_000021.9",
                 "NC_000022.11", "NC_000023.11", "NC_000024.10",
                 "NC_012920.1")
        len <- c(248956422, 242193529, 198295559, 190214555, 181538259,
                 170805979, 159345973, 145138636, 138394717, 133797422,
                 135086622, 133275309, 114364328, 107043718, 101991189,
                 90338345, 83257441, 80373285, 58617616, 64444167,
                 46709983, 50818468, 156040895, 57227415, 16569)
    }
    data.frame(name = name, accession = acc, length = as.integer(len),
               circular = name == "MT", stringsAsFactors = FALSE)
}

# NCBI's base URL for dbSNP.
ncbi_dbsnp_base <- "https://ftp.ncbi.nih.gov/snp"

# The VCF directory of release 'dbSNP' in NCBI's archive, or of the latest
# release.
ncbi_vcf_dir_url <- function(dbSNP, latest = FALSE) {
    if (latest) paste0(ncbi_dbsnp_base, "/latest_release/VCF/") else
        sprintf("%s/archive/b%d/VCF/", ncbi_dbsnp_base, as.integer(dbSNP))
}

# The VCF file of genome build 'ref' ("GRCH37"/"GRCH38") named in 'listing'
# (the lines of NCBI's directory listing): list(file, suffix, assembly,
# md5 = whether a .md5 file is listed beside it). The assembly is
# GCF_000001405.25 for GRCh37 and GCF_000001405.<26 + patch> for GRCh38; for
# GRCh38 the highest suffix listed is taken. NULL when the listing has none.
ncbi_vcf_file <- function(ref, listing) {
    hrefs <- unlist(regmatches(listing, gregexpr(
        "GCF_000001405\\.[0-9]+\\.gz(\\.md5)?(?=[\"<])", listing,
        perl = TRUE)))
    files <- unique(hrefs[!grepl("\\.md5$", hrefs)])
    suffix <- as.integer(sub("^GCF_000001405\\.([0-9]+)\\.gz$", "\\1", files))
    keep <- if (ref == "GRCH37") suffix == 25L else suffix >= 26L
    if (!any(keep)) return(NULL)
    s <- max(suffix[keep])
    file <- sprintf("GCF_000001405.%d.gz", s)
    list(file = file, suffix = s,
         assembly = if (s == 25L) "GRCh37.p13" else
             sprintf("GRCh38.p%d", s - 26L),
         md5 = paste0(file, ".md5") %in% hrefs)
}

# The URL of the VCF of release 'dbSNP' on build 'ref', given the directory
# 'listing' (as ncbi_vcf_file); 'latest' when the listing is of
# latest_release. A pure function: nothing is fetched.
ncbi_vcf_url <- function(dbSNP, ref, listing, latest = FALSE) {
    f <- ncbi_vcf_file(toupper(ref), listing)
    if (is.null(f)) return(NULL)
    paste0(ncbi_vcf_dir_url(dbSNP, latest), f$file)
}

# The dbSNP build named in NCBI's latest_release/release_notes.txt, or NA.
ncbi_release_of_notes <- function(lines) {
    m <- regmatches(lines, regexpr("(?i)dbSNP build [0-9]+", lines,
                                   perl = TRUE))
    if (length(m) == 0L) return(NA_integer_)
    as.integer(sub("(?i)dbSNP build ", "", m[1L], perl = TRUE))
}

## The network: three functions, so that tests can replace them.

# The lines of the text at 'url', or NULL when it cannot be fetched (not
# found, no network).
ncbi_http_text <- function(url) {
    tryCatch({
        con <- suppressWarnings(url(url, open = "r"))
        on.exit(close(con))
        suppressWarnings(readLines(con, warn = FALSE))
    }, error = function(e) NULL)
}

# The HTTP status, Content-Length (NA when absent) and whether the server
# takes byte ranges, of 'url'.
ncbi_http_head <- function(url) {
    h <- tryCatch(curlGetHeaders(url, redirect = TRUE),
                  error = function(e) stop(
                      "prebuild_tables: cannot reach ", url, ": ",
                      conditionMessage(e), call. = FALSE))
    status <- attr(h, "status")
    len <- grep("^content-length:", h, ignore.case = TRUE, value = TRUE)
    len <- if (length(len)) suppressWarnings(as.numeric(
        trimws(sub("^[^:]*:", "", len[length(len)])))) else NA_real_
    ranges <- any(grepl("^accept-ranges:\\s*bytes", h, ignore.case = TRUE))
    list(status = status, length = len, ranges = ranges)
}

# Append the bytes of 'url' from byte 'from' (0-based) to the file 'dest'
# (of 'from' bytes). The bytes from 'from' on are fetched into a file beside
# 'dest' and appended to it (download.file's mode "ab" crashes R 4.5's
# libcurl method); a server that ignores the byte range sends the whole
# file, which then replaces 'dest'.
ncbi_http_get <- function(url, dest, from = 0) {
    old <- options(timeout = max(getOption("timeout"), 7L * 24L * 3600L))
    on.exit(options(old))
    target <- if (from > 0) paste0(dest, ".range") else dest
    headers <- if (from > 0)
        c(Range = sprintf("bytes=%s-", format(from, scientific = FALSE)))
    status <- utils::download.file(url, target, method = "libcurl",
                                   mode = "wb", quiet = TRUE,
                                   headers = headers)
    if (!identical(as.integer(status), 0L))
        stop("prebuild_tables: the download of ", url, " failed",
             call. = FALSE)
    if (from > 0) {
        on.exit(unlink(target), add = TRUE)
        size <- ncbi_http_head(url)$length
        if (!is.na(size) && file.size(target) == size) {
            # the whole file: the range was ignored
            if (!file.rename(target, dest))
                stop("prebuild_tables: cannot rename ", target,
                     call. = FALSE)
        } else if (!file.append(dest, target)) {
            stop("prebuild_tables: cannot append to ", dest, call. = FALSE)
        }
    }
    invisible(dest)
}

# Where release 'dbSNP' of build 'ref' is on NCBI's server: list(url, file,
# assembly, md5_url or NULL). Looks in archive/b<dbSNP>/VCF/, then in
# latest_release/ when its release notes name that release; stops with a
# message naming both places otherwise.
ncbi_locate <- function(dbSNP, ref) {
    dir <- ncbi_vcf_dir_url(dbSNP)
    listing <- ncbi_http_text(dir)
    f <- if (is.null(listing)) NULL else ncbi_vcf_file(ref, listing)
    if (is.null(f)) {
        notes <- ncbi_http_text(paste0(ncbi_dbsnp_base,
                                       "/latest_release/release_notes.txt"))
        latest <- if (is.null(notes)) NA_integer_ else
            ncbi_release_of_notes(notes)
        if (!is.na(latest) && latest == dbSNP) {
            dir <- ncbi_vcf_dir_url(dbSNP, latest = TRUE)
            listing <- ncbi_http_text(dir)
            f <- if (is.null(listing)) NULL else ncbi_vcf_file(ref, listing)
        }
        if (is.null(f))
            stop("prebuild_tables: NCBI has no dbSNP ", dbSNP, " VCF for ",
                 if (ref == "GRCH37") "GRCh37" else "GRCh38", " in ",
                 ncbi_vcf_dir_url(dbSNP), if (is.na(latest))
                     " (and NCBI's latest release could not be read)"
                 else paste0(" nor in latest_release (dbSNP ", latest,
                             ")"), ".", call. = FALSE)
    }
    list(url = paste0(dir, f$file), file = f$file, assembly = f$assembly,
         md5_url = if (f$md5) paste0(dir, f$file, ".md5"))
}

# Download 'url' to 'dest', resuming a partial download ('dest'.part) and
# checking the size against the server's Content-Length and the md5 sum
# against 'md5_url' when NCBI publishes one. Returns 'dest' with attribute
# "checked" ("md5" or "size").
ncbi_download <- function(url, dest, md5_url = NULL, verbose = TRUE) {
    msg <- function(...) if (verbose) message(...)
    head <- ncbi_http_head(url)
    if (!identical(as.integer(head$status), 200L))
        stop("prebuild_tables: ", url, " answered HTTP ", head$status,
             call. = FALSE)
    size <- head$length
    md5 <- NULL
    if (!is.null(md5_url)) {
        txt <- ncbi_http_text(md5_url)
        md5 <- if (is.null(txt)) NULL else
            regmatches(txt, regexpr("^[0-9a-fA-F]{32}", txt))
        if (length(md5) != 1L)
            stop("prebuild_tables: cannot read the md5 sum at ", md5_url,
                 call. = FALSE)
        md5 <- tolower(md5)
    }
    have_done <- file.exists(dest) && !is.na(size) &&
        file.size(dest) == size
    if (!have_done) {
        part <- paste0(dest, ".part")
        from <- if (file.exists(part)) file.size(part) else 0
        if (from > 0 && (!head$ranges || is.na(size) || from > size)) {
            unlink(part)
            from <- 0
        }
        if (is.na(size) || from < size) {
            msg(if (from > 0) "Resuming" else "Downloading", " ", url,
                if (!is.na(size)) paste0(" (", format(size, big.mark = ",",
                                                      scientific = FALSE),
                                         " bytes)"),
                " to ", part, if (from > 0)
                    paste0(" from byte ", format(from, big.mark = ",",
                                                 scientific = FALSE)), ".")
            ncbi_http_get(url, part, from)
        }
        got <- file.size(part)
        if (!is.na(size) && got != size)
            stop("prebuild_tables: the download of ", url, " stopped at ",
                 format(got, scientific = FALSE), " of ",
                 format(size, scientific = FALSE), " bytes; call ",
                 "prebuild_tables again to resume it.", call. = FALSE)
        if (!file.rename(part, dest))
            stop("prebuild_tables: cannot rename ", part, call. = FALSE)
    }
    if (!is.null(md5)) {
        msg("Checking the md5 sum of ", dest, ".")
        got <- unname(tools::md5sum(dest))
        if (!identical(got, md5)) {
            bad <- paste0(dest, ".bad-md5")
            file.rename(dest, bad)
            stop("prebuild_tables: the md5 sum of the download (", got,
                 ") is not NCBI's (", md5, "); it was renamed ", bad,
                 "; call prebuild_tables again to download it again.",
                 call. = FALSE)
        }
        checked <- "md5"
    } else {
        msg("NCBI publishes no checksum for ", basename(dest), " in this ",
            "release: its size was checked against the server's ",
            "Content-Length, and its gzip stream is checked while it is ",
            "read.")
        checked <- "size"
    }
    structure(dest, checked = checked)
}

## Reading the VCF

# The dbSNP build and the reference assembly the header of 'vcf' names
# (##dbSNP_BUILD_ID=, ##reference=), NA where it names none or cannot be
# read (a damaged file is then reported by the full read).
ncbi_vcf_header <- function(vcf) {
    tryCatch(ncbi_vcf_header_lines(vcf), error = function(e)
        list(dbSNP = NA_integer_, reference = NA_character_))
}

ncbi_vcf_header_lines <- function(vcf) {
    con <- gzfile(vcf, "r")
    on.exit(close(con))
    h <- character(0)
    repeat {
        l <- suppressWarnings(readLines(con, n = 100L, warn = FALSE))
        h <- c(h, l)
        if (length(l) < 100L || any(!startsWith(l, "##"))) break
    }
    h <- h[startsWith(h, "##")]
    val <- function(key) {
        v <- sub(paste0("^##", key, "="), "",
                 h[startsWith(h, paste0("##", key, "="))])
        if (length(v)) trimws(v[1L]) else NA_character_
    }
    list(dbSNP = suppressWarnings(as.integer(val("dbSNP_BUILD_ID"))),
         reference = val("reference"))
}

# The 28-byte end-of-file block of a bgzip file.
bgzf_eof <- as.raw(c(0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0,
                     0x42, 0x43, 0x02, 0, 0x1b, 0, 0x03, 0, 0, 0, 0, 0, 0,
                     0, 0, 0))

# Stop when the gzip file 'path' is cut short: it must end with bgzip's
# end-of-file block, or (plain gzip, one member) its trailer must give the
# length 'nbytes' that was read (modulo 2^32). A file that is not gzip is
# not checked.
ncbi_check_gzip_end <- function(path, nbytes) {
    size <- file.size(path)
    con <- file(path, "rb")
    on.exit(close(con))
    magic <- readBin(con, "raw", 2L)
    if (!identical(magic, as.raw(c(0x1f, 0x8b)))) return(invisible("plain"))
    if (size < 28) stop("prebuild_tables: ", path, " is cut short",
                        call. = FALSE)
    seek(con, size - 28)
    tail <- readBin(con, "raw", 28L)
    if (identical(tail, bgzf_eof)) return(invisible("bgzip"))
    isize <- sum(as.numeric(tail[25:28]) * 256^(0:3))
    if (isize != nbytes %% 2^32)
        stop("prebuild_tables: ", path, " is cut short or damaged: its ",
             "gzip trailer gives ", format(isize, scientific = FALSE),
             " bytes (mod 2^32) but ", format(nbytes %% 2^32,
                                              scientific = FALSE),
             " were read. Remove it and download it again.", call. = FALSE)
    invisible("gzip")
}

# Read the VCF 'vcf' into per-sequence files in 'tmp' (C_vcf_*), for the
# sequences of 'seqs' (ncbi_seq_table). Returns what C_vcf_finish returns,
# plus the bytes read and the kind of compression.
ncbi_read_vcf <- function(vcf, seqs, tmp, verbose = TRUE,
                          chunk = 64L * 1024L * 1024L) {
    st <- .Call(C_vcf_open, tmp, seqs$accession)
    con <- gzfile(vcf, "rb")
    on.exit(close(con))
    nbytes <- 0
    next_msg <- 1e10
    withCallingHandlers({
        repeat {
            b <- readBin(con, "raw", chunk)
            if (length(b) == 0L) break
            nbytes <- nbytes + length(b)
            .Call(C_vcf_feed, st, b)
            if (verbose && nbytes >= next_msg) {
                message("  ", format(nbytes / 1e9, nsmall = 0, digits = 4),
                        " GB of VCF read")
                next_msg <- next_msg + 1e10
            }
        }
    }, warning = function(w) {
        stop("prebuild_tables: the gzip stream of ", vcf, " is damaged (",
             conditionMessage(w), "). Remove it and download it again.",
             call. = FALSE)
    })
    res <- .Call(C_vcf_finish, st)
    res$bytes <- nbytes
    res$compression <- ncbi_check_gzip_end(vcf, nbytes)
    res
}

## Writing the store

# Write the store of the VCF 'vcf' (build 'ref', release 'dbSNP', for the
# SNPlocs package name 'pkgname') into 'dir', which must be new or empty;
# 'source' describes where the VCF came from, for the manifest.
dbsnp_store_write_ncbi <- function(vcf, dir, pkgname, dbSNP, ref, assembly,
                                   source, verbose = TRUE) {
    msg <- function(...) if (verbose) message(...)
    seqs <- ncbi_seq_table(ref)
    parts <- file.path(dir, "parts")
    dir.create(parts)
    msg("Reading ", vcf, ".")
    t0 <- proc.time()[["elapsed"]]
    r <- ncbi_read_vcf(vcf, seqs, parts, verbose = verbose)
    cnt <- r$counts
    msg("Read ", format(cnt[["lines"]], big.mark = ",", scientific = FALSE),
        " variant lines in ", round(proc.time()[["elapsed"]] - t0), " s: ",
        format(cnt[["kept"]], big.mark = ",", scientific = FALSE),
        " single-nucleotide variants kept; skipped ",
        format(cnt[["not_snv"]], big.mark = ",", scientific = FALSE),
        " other variants, ",
        format(cnt[["other_contig"]], big.mark = ",", scientific = FALSE),
        " on other contigs, ",
        format(cnt[["no_rs_id"]] + cnt[["malformed"]], big.mark = ",",
               scientific = FALSE), " without an rs ID or malformed.")
    rows <- r$rows
    if (sum(rows) == 0)
        stop("prebuild_tables: ", vcf, " holds no single-nucleotide ",
             "variant on the ", if (ref == "GRCH37") "GRCh37" else "GRCh38",
             " chromosomes (", paste(utils::head(seqs$accession, 2L),
                                     collapse = ", "), ", ...); is it the ",
             "VCF of that build?", call. = FALSE)
    if (sum(rows) >= .Machine$integer.max)
        stop("prebuild_tables: more rows than the store can index",
             call. = FALSE)
    paths <- stats::setNames(file.path(dir, dbsnp_store_files),
                             names(dbsnp_store_files))
    part_path <- function(k, ext) file.path(parts, sprintf("seq%d.%s", k, ext))

    ## one sequence after another, sorted by position where the VCF is not
    msg("Writing positions, alleles and rsIDs by row.")
    for (p in paths[c("pos", "alleles", "rs_by_row")]) file.create(p)
    for (k in seq_len(nrow(seqs))) {
        if (rows[k] == 0) next
        f <- c(pos = part_path(k, "pos"), alleles = part_path(k, "all"),
               rs_by_row = part_path(k, "rs"))
        if (!r$sorted[k]) ncbi_sort_part(f, rows[k])
        for (j in names(f)) {
            if (!file.append(paths[[j]], f[[j]]))
                stop("prebuild_tables: cannot write ", paths[[j]],
                     call. = FALSE)
            unlink(f[[j]])
        }
    }
    unlink(parts, recursive = TRUE)

    ## rs -> row; an rs number on several rows keeps its last
    msg("Writing the rsID index.")
    map_entries <- r$max_rs + 1
    dup <- .Call(C_store_map_from_file, paths[["rs_map"]],
                 paths[["rs_by_row"]], map_entries)
    if (length(dup)) {
        msg("Dropping ", format(length(dup), big.mark = ","), " rows whose ",
            "rs number a later row holds.")
        # per sequence, the rows dropped
        ends <- cumsum(rows)
        rows <- rows - tabulate(findInterval(dup - 1, ends) + 1L,
                                nbins = length(rows))
        .Call(C_store_drop_rows,
              unname(paths[c("pos", "alleles", "rs_by_row")]),
              c(4L, 1L, 4L), dup)
        dup2 <- .Call(C_store_map_from_file, paths[["rs_map"]],
                      paths[["rs_by_row"]], map_entries)
        if (length(dup2))
            stop("prebuild_tables: the rsID index still has repeated rs ",
                 "numbers", call. = FALSE)
    }
    nrows <- sum(rows)

    ## batches of 200,000 rows within each sequence
    seq_of_batch <- rep(seq_len(nrow(seqs)), ceiling(rows / 2e5))
    bs <- unlist(lapply(rows, function(n) {
        if (n == 0) return(integer(0))
        nb <- ceiling(n / 2e5)
        as.integer(c(rep(2e5, nb - 1), n - 2e5 * (nb - 1)))
    }))
    writeBin(bs, paths[["batchsizes"]], size = 4L)
    last <- cumsum(as.numeric(bs))
    first <- last - bs + 1
    bpos_first <- .Call(C_store_int32_at, paths[["pos"]], as.integer(first))
    bpos_last <- .Call(C_store_int32_at, paths[["pos"]], as.integer(last))
    si <- GenomeInfoDb::Seqinfo(seqnames = seqs$name,
                                seqlengths = seqs$length,
                                isCircular = seqs$circular,
                                genome = assembly)
    spatial <- GenomicRanges::GRanges(
        factor(seqs$name[seq_of_batch], levels = seqs$name),
        IRanges::IRanges(bpos_first, bpos_last), seqinfo = si)
    S4Vectors::mcols(spatial)$batchsize <- bs

    ## the same rows as a SNPlocs-style OnDiskLongTable
    msg("Writing the rows as an OnDiskLongTable.")
    ncbi_write_odlt(file.path(dir, "odlt"), paths, spatial, bs,
                    rowids_double = r$max_rs > .Machine$integer.max)

    runs <- dbsnp_seq_runs_of(spatial, bs)
    pos_sorted <- isTRUE(.Call(C_store_pos_sorted, paths[["pos"]],
                               as.numeric(runs$first), as.numeric(runs$last)))
    write.dcf(data.frame(
        format = store_format_version, package = pkgname,
        version = ncbi_store_version, endian = .Platform$endian,
        rows = format(nrows, scientific = FALSE), batches = length(bs),
        rowids_type = if (r$max_rs > .Machine$integer.max) "double" else
            "integer",
        rowid_tables = paste0("rowids", seq_len(ncbi_rowid_tables(nrows)),
                              collapse = ","),
        map_entries = format(map_entries, scientific = FALSE),
        pos_sorted = if (pos_sorted) "yes" else "no",
        seq_names = paste(runs$name, collapse = ","),
        seq_first = paste(sprintf("%.0f", runs$first), collapse = ","),
        seq_last = paste(sprintf("%.0f", runs$last), collapse = ","),
        source = source, dbSNP = dbSNP, assembly = assembly,
        vcf_lines = format(cnt[["lines"]], scientific = FALSE),
        vcf_bytes = format(r$bytes, scientific = FALSE),
        dropped_repeated_rs = length(dup),
        built = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
        stringsAsFactors = FALSE),
        file = file.path(dir, "manifest.dcf"))
    invisible(dir)
}

# The version a route-2 store is filed under, in place of the SNPlocs
# package's version.
ncbi_store_version <- "ncbi"

# The number of rowid files of a table of 'nrows' rows (as SNPlocs packages
# have: six for the large tables).
ncbi_rowid_tables <- function(nrows) if (nrows >= 6) 6L else 1L

# The first and last row of each sequence of 'spatial' (batch sizes 'bs').
dbsnp_seq_runs_of <- function(spatial, bs) {
    sn <- as.character(GenomeInfoDb::seqnames(spatial))
    r <- rle(sn)
    last <- cumsum(as.numeric(bs))[cumsum(r$lengths)]
    data.frame(name = r$values, first = c(0, last[-length(last)]) + 1,
               last = last, stringsAsFactors = FALSE)
}

# Sort the rows of one sequence's part files 'f' (pos, alleles, rs_by_row;
# 'n' rows) by position, keeping the file's order at equal positions.
ncbi_sort_part <- function(f, n) {
    pos <- readBin(f[["pos"]], "integer", n = n, size = 4L)
    o <- order(pos, method = "radix")
    writeBin(pos[o], f[["pos"]], size = 4L)
    rm(pos)
    a <- readBin(f[["alleles"]], "raw", n = n)
    writeBin(a[o], f[["alleles"]])
    rm(a)
    rs <- readBin(f[["rs_by_row"]], "integer", n = n, size = 4L)
    writeBin(rs[o], f[["rs_by_row"]], size = 4L)
    invisible()
}

# Write the store's rows (files 'paths') as a SNPlocs-style OnDiskLongTable
# in 'odir': columns pos and alleles in the batches of 'spatial' (batch
# sizes 'bs'), one sequence at a time, then the rsIDs in rowid files.
ncbi_write_odlt <- function(odir, paths, spatial, bs, rowids_double) {
    bsg <- asNamespace("BSgenome")
    write_odlt <- get0("writeOnDiskLongTable", envir = bsg,
                       mode = "function", inherits = FALSE)
    if (is.null(write_odlt))
        stop("prebuild_tables: this BSgenome version is not supported",
             call. = FALSE)
    dir.create(odir)
    sn <- as.character(GenomeInfoDb::seqnames(spatial))
    last <- cumsum(as.numeric(bs))
    first <- last - bs + 1
    append <- FALSE
    for (s in unique(sn)) {
        b <- which(sn == s)
        r1 <- first[b[1L]]
        n <- last[b[length(b)]] - r1 + 1
        pos <- ncbi_read_rows(paths[["pos"]], "integer", 4L, r1, n)
        alleles <- ncbi_read_rows(paths[["alleles"]], "raw", 1L, r1, n)
        df <- data.frame(pos = pos)
        df$alleles <- alleles
        write_odlt(df, odir, spatial_index = spatial[b], append = append)
        append <- TRUE
    }
    nrows <- sum(as.numeric(bs))
    ntab <- ncbi_rowid_tables(nrows)
    chunks <- IRanges::breakInChunks(nrows, nchunk = ntab)
    for (i in seq_len(ntab)) {
        rows <- seq.int(BiocGenerics::start(chunks)[i],
                        BiocGenerics::end(chunks)[i])
        ids <- .Call(C_store_uint32_at, paths[["rs_by_row"]], rows,
                     rowids_double)
        saveRDS(ids, file.path(odir, if (ntab == 1L) "rowids.rds" else
            paste0("rowids", i, ".rds")), compress = FALSE)
    }
    invisible(odir)
}

# 'n' values of 'what' ('size' bytes each) from row 'first' of 'path'.
ncbi_read_rows <- function(path, what, size, first, n) {
    con <- file(path, "rb")
    on.exit(close(con))
    seek(con, (first - 1) * size)
    if (what == "raw") readBin(con, "raw", n = n) else
        readBin(con, what, n = n, size = size)
}

# The SNPlocs object of the route-2 store in 'dir' (manifest source ncbi):
# its OnDiskLongTable, described as a SNPlocs package of that release would
# describe it. NULL when 'dir' holds no such store.
ncbi_store_snplocs <- function(dir) {
    mpath <- file.path(dir, "manifest.dcf")
    odir <- file.path(dir, "odlt")
    if (!file.exists(mpath) || !dir.exists(odir)) return(NULL)
    m <- as.list(read.dcf(mpath, all = TRUE)[1L, ])
    if (!identical(m$version, ncbi_store_version) || is.null(m$assembly))
        return(NULL)
    new_snplocs <- get0("new_ODLT_SNPlocs", envir = asNamespace("BSgenome"),
                        mode = "function", inherits = FALSE)
    if (is.null(new_snplocs)) return(NULL)
    grch38 <- grepl("^GRCh38", m$assembly)
    seqs <- ncbi_seq_table(if (grch38) "GRCH38" else "GRCH37")
    si <- GenomeInfoDb::Seqinfo(seqnames = seqs$name,
                                seqlengths = seqs$length,
                                isCircular = seqs$circular,
                                genome = m$assembly)
    patch <- sub("^GRCh3[78]\\.p", "", m$assembly)
    refgen <- GenomeInfoDb::GenomeDescription(
        organism = "Homo sapiens", common_name = "Human",
        provider = "NCBI", provider_version = m$assembly,
        release_date = NA_character_,
        release_name = paste0(if (grch38) "GRCh38" else "GRCh37",
                              " Patch Release ", patch),
        seqinfo = si)
    ucsc <- if (grch38) "BSgenome.Hsapiens.UCSC.hg38" else
        "BSgenome.Hsapiens.UCSC.hg19"
    compat <- stats::setNames(list(stats::setNames(
        seqs$name, ifelse(seqs$name == "MT", "chrM",
                          paste0("chr", seqs$name)))), ucsc)
    release <- paste0("dbSNP Human Build ", m$dbSNP)
    new_snplocs("dbSNP", release, NA_character_, release, m$source,
                substr(m$built, 1L, 10L), refgen, compat, m$package, odir)
}

# The route-2 store of release 'dbSNP' on build 'ref' under the store root,
# as a SNPlocs object (ncbi_store_snplocs), or NULL when there is none.
ncbi_snplocs_for <- function(dbSNP, ref) {
    if (!dbsnp_store_supported()) return(NULL)
    tryCatch({
        pkgname <- sprintf("SNPlocs.Hsapiens.dbSNP%d.GRCh%s",
                           as.integer(dbSNP),
                           if (toupper(ref) == "GRCH37") "37" else "38")
        dir <- dbsnp_store_path(dbsnp_store_root(), pkgname,
                                ncbi_store_version)
        x <- ncbi_store_snplocs(dir)
        if (is.null(x) || is.null(dbsnp_store_open(dir, x@snp_table, pkgname,
                                                   ncbi_store_version)))
            NULL else x
    }, error = function(e) NULL)
}

# Route 2 of prebuild_tables(): find (or take 'vcf'), download and build.
prebuild_tables_ncbi <- function(dbSNP, ref, root, pkgname, vcf = NULL,
                                 download_dir = NULL, overwrite = FALSE,
                                 verbose = TRUE) {
    msg <- function(...) if (verbose) message(...)
    dir <- dbsnp_store_path(root, pkgname, ncbi_store_version)
    if (!overwrite && !is.null(x <- ncbi_store_snplocs(dir))) {
        have <- tryCatch(dbsnp_store_open(dir, x@snp_table, pkgname,
                                          ncbi_store_version),
                         error = function(e) NULL)
        if (!is.null(have)) {
            msg("The dbSNP store for dbSNP ", dbSNP, " from NCBI exists: ",
                dir)
            return(invisible(dir))
        }
    }
    if (is.null(vcf)) {
        loc <- ncbi_locate(dbSNP, ref)
        if (is.null(download_dir))
            download_dir <- file.path(root, "ncbi", paste0("b", dbSNP))
        dir.create(download_dir, recursive = TRUE, showWarnings = FALSE)
        if (!dir.exists(download_dir))
            stop("prebuild_tables: cannot create ", download_dir,
                 call. = FALSE)
        vcf <- ncbi_download(loc$url, file.path(download_dir, loc$file),
                             md5_url = loc$md5_url, verbose = verbose)
        source <- loc$url
        assembly <- loc$assembly
    } else {
        if (!is.character(vcf) || length(vcf) != 1L || is.na(vcf) ||
            !file.exists(vcf))
            stop("prebuild_tables: `vcf` must be the path of an existing ",
                 "file.", call. = FALSE)
        vcf <- normalizePath(vcf)
        f <- ncbi_vcf_file(ref, paste0("\"", basename(vcf), "\""))
        assembly <- if (!is.null(f)) f$assembly else
            if (ref == "GRCH37") "GRCh37.p13" else "GRCh38"
        source <- vcf
    }
    h <- ncbi_vcf_header(vcf)
    if (!is.na(h$dbSNP) && h$dbSNP != dbSNP)
        stop("prebuild_tables: ", vcf, " is dbSNP ", h$dbSNP, " (its ",
             "header says so), not dbSNP ", dbSNP, ".", call. = FALSE)
    if (!is.na(h$reference)) {
        if (!startsWith(toupper(h$reference), ref))
            stop("prebuild_tables: ", vcf, " is on ", h$reference,
                 " (its header says so), not ",
                 if (ref == "GRCH37") "GRCh37" else "GRCh38", ".",
                 call. = FALSE)
        assembly <- h$reference
    }
    parent <- dirname(dir)
    dir.create(parent, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(parent) || file.access(parent, 2L) != 0L)
        stop("prebuild_tables: cannot write to ", parent, "; give a ",
             "`store_dir` you can write to.", call. = FALSE)
    for (d in stale_store_dirs(dir)) {
        msg("Removing ", d, ", left by an earlier build.")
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
    msg("Building the dbSNP store for dbSNP ", dbSNP, " (",
        if (ref == "GRCH37") "GRCh37" else "GRCh38", ") from ", vcf,
        " in ", dir)
    dbsnp_store_write_ncbi(vcf, tmp, pkgname, dbSNP, ref, assembly, source,
                           verbose = verbose)
    unlink(file.path(tmp, store_owner_file))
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
    x <- ncbi_store_snplocs(dir)
    if (is.null(x) || is.null(dbsnp_store_open(dir, x@snp_table, pkgname,
                                               ncbi_store_version)))
        stop("prebuild_tables: the store written to ", dir,
             " does not open", call. = FALSE)
    msg("Done: ", dir)
    invisible(dir)
}
