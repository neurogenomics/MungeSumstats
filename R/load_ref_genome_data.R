#' Load the reference genome data for SNPs of interest
#'
#' @param snps Character vector SNPs by rs_id from sumstats file of interest.
#' @param ref_genome Name of the reference genome used for the GWAS
#'  (GRCh37 or GRCh38)
#' @param dbSNP version of dbSNP to be used (144 or 155)
#' @param dbSNP_tarball Pass local versions of dbSNP in tarball format. Default 
#' of NULL uses the dbSNP version passed in `dbSNP` parmeter. `dbSNP_tarball` 
#' was enabled to help with dbSNP versions >=156, after the decision to no 
#' longer provide dbSNP releases as bioconductor packages. dbSNP 156 tarball is 
#' available here: http://149.165.171.124/SNPlocs/.
#' @param msg Optional name of the column missing from the dataset in question.
#'  Default is NULL
#' @param chr_filt Internal for testing - filter reference genomes and sumstats
#' to specific chromosomes for testing. Pass a list of chroms in format: 
#' c("1","2"). Default is NULL i.e. no filtering.
#' @return data table of snpsById, filtered to SNPs of interest.
#' @importFrom data.table setDT setkey := setnames setorder
#' @importFrom BSgenome snpsById
#' @importFrom stringr str_sub
#' @source 
#' \code{
#' sumstats_dt <- formatted_example()
#' rsids <- MungeSumstats:::load_ref_genome_data(snps = sumstats_dt$SNP,
#'                                               ref_genome = "GRCH37",
#'                                               dbSNP=144)
#' }
load_ref_genome_data <- function(snps, 
                                 ref_genome,
                                 dbSNP=c(144,155),
                                 dbSNP_tarball = NULL,
                                 msg = NULL,
                                 chr_filt = NULL) {
    
    SNP <- NULL
    SNP_LOC_DATA <- load_snp_loc_data(
      ref_genome = ref_genome,
      dbSNP = dbSNP,
      dbSNP_tarball = dbSNP_tarball,
      msg = NULL
    )
    # Get correct ref genome
    message("Loading reference genome data.")
    genome <- ref_genome_bsgenome(ref_genome)

    #snps can contain odd characters, need to sort these
    #so the snp should be all numeric or should start with rs and then be 
    #numeric. Find any that aren't and exclude these. The rs id can be inferred
    #in a later function
    messager("Preprocessing RSIDs.") 
    snps <- snps[snp_tail_is_numeric(snps)]
    #need to make snps unique for cases where non bi-allelic or indels
    snps <- unique(snps)
    
    messager("Validating RSIDs of",formatC(length(snps),big.mark = ","),
             "SNPs using BSgenome::snpsById...")
    #this is memory intensive
    #if user specifies for testing, filt to a specific chr 
    #chr should be in format "1", "2" etc
    if(!is.null(chr_filt)){
      #from here: https://support.bioconductor.org/p/83588/
      keepBSgenomeSequences <- function(genome, seqnames)
      {
        stopifnot(all(seqnames %in% seqnames(genome)))
        genome@user_seqnames <- setNames(seqnames, seqnames)
        genome@seqinfo <- genome@seqinfo[seqnames]
        genome
      }
      genome <- keepBSgenomeSequences(genome, chr_filt)
      #can't find a method to filter ODLT_SNPlocs object ....
      #SNP_LOC_DATA <- SNP_LOC_DATA[[chr_filt]]
    }
    rsids <- NULL
    tm <- system.time({
        rsids <- rsids_from_store(x = SNP_LOC_DATA, ids = snps,
                                  genome = genome)
        if (is.null(rsids))
            gr_rsids <- snps_by_id(
                x = SNP_LOC_DATA,
                ids = snps,
                genome = genome
            )
    }, gcFirst = FALSE)
    messager("BSgenome::snpsById done in",round(tm[[3]]),"seconds.")
     
    if (is.null(rsids)) rsids <- gpos_to_dt(gr_rsids)
    data.table::setnames(rsids, "RefSNP_id", "SNP")
    setkey_snp(rsids)
    return(rsids)
}


#' Look up SNPs by rsID, as BSgenome::snpsById(ifnotfound = "drop")
#'
#' Returns exactly what \code{BSgenome::snpsById(x, ids, genome = genome,
#' ifnotfound = "drop")} returns. BSgenome locates the ids with
#' \code{match(ids, table)} for each of the SNPlocs package's rowid tables,
#' which builds a hash table of every rsID in dbSNP (hundreds of millions)
#' on each call. Here each table is matched against the ids instead,
#' \code{match(table, ids)}, so only the ids are hashed and each table is
#' scanned once. Any other kind of \code{x}, or a BSgenome without the
#' helpers this relies on, goes through \code{BSgenome::snpsById}.
#' @param x A SNPlocs object.
#' @param ids Character vector of rsIDs.
#' @param genome BSgenome object used to infer the reference alleles.
#' @return GPos object, as \code{BSgenome::snpsById}.
#' @noRd
snps_by_id <- function(x, ids, genome) {
    ns <- asNamespace("BSgenome")
    helpers <- c("ids2rowids", "get_rowids_env", ".as_GPos")
    helpers <- lapply(stats::setNames(helpers, helpers), function(h)
        get0(h, envir = ns, mode = "function", inherits = FALSE))
    if (!methods::is(x, "ODLT_SNPlocs") ||
        any(vapply(helpers, is.null, logical(1)))) {
        return(BSgenome::snpsById(x = x, ids = ids, genome = genome,
                                  ifnotfound = "drop"))
    }
    user_rowids <- rs_ids_to_numbers(ids, helpers$ids2rowids)
    genome <- ncbi_styled_genome(genome)
    store <- dbsnp_store_for(x)
    as_df <- get0(".as_DataFrame", envir = ns, mode = "function",
                  inherits = FALSE)
    if (!is.null(store) && !is.null(as_df)) {
        # The store (prebuild_tables) holds the rows of the same table: each
        # id's row from its rs -> row map, then the rows' pos and alleles,
        # and their seqnames as getRowsFromOnDiskLongTable makes them. If
        # the store cannot be read, the package's table is read below.
        odlt <- x@snp_table
        df <- store_or_null({
            rowidx <- dbsnp_store_rows(store, user_rowids)
            found <- !is.na(rowidx)
            rows <- rowidx[found]
            if (length(rows) == 0L) {
                df <- BSgenome::getRowsFromOnDiskLongTable(
                    odlt, rows, with.rowids = FALSE)
            } else {
                x_seqnames <- S4Vectors::rep.int(
                    GenomeInfoDb::seqnames(BSgenome::spatialIndex(odlt)),
                    BSgenome::batchsizes(odlt))
                df <- as_df(list(pos = dbsnp_store_pos(store, rows),
                                 alleles = dbsnp_store_alleles(store, rows)),
                            x_seqnames[rows], NULL, nrows = length(rows))
            }
            df$rowids <- ids[found]
            df
        }, store)
        if (!is.null(df)) {
            x_seqinfo <- GenomeInfoDb::seqinfo(BSgenome::spatialIndex(odlt))
            return(as_gpos_with_alleles(helpers$.as_GPos, df, x_seqinfo,
                                        drop.rs.prefix = TRUE,
                                        genome = genome))
        }
    }
    prefill_rowids_cache(x@snp_table)
    rowids_env <- helpers$get_rowids_env(x@snp_table)
    keys <- ls(rowids_env, sorted = TRUE)
    if (length(keys) == 0L)
        stop("BSgenome internal error: data contains no SNP ids")
    rowidx <- lookup_rowids_inverted(user_rowids, rowids_env, keys)
    found <- !is.na(rowidx)
    df <- BSgenome::getRowsFromOnDiskLongTable(x@snp_table, rowidx[found],
                                               with.rowids = FALSE)
    df$rowids <- ids[found]
    x_seqinfo <- GenomeInfoDb::seqinfo(BSgenome::spatialIndex(x@snp_table))
    as_gpos_with_alleles(helpers$.as_GPos, df, x_seqinfo,
                         drop.rs.prefix = TRUE, genome = genome)
}

# gpos_to_dt(snps_by_id(x, ids, genome)) on the dbSNP store's path, built
# from the store's vectors without the GPos: the columns
# setDT(data.frame(gpos)) gives (seqnames as a factor over the seqinfo's
# levels, pos, strand, RefSNP_id, alleles_as_ambig, genome_compat,
# ref_allele, alt_alleles), with alt_alleles' cells shared per (code, base)
# pair as gpos_to_dt shares them. NULL, so that the caller takes snps_by_id,
# when there is no store, BSgenome lacks a helper snps_by_id relies on, no
# id is found, a row's sequence is not in the seqinfo or its position is
# outside the sequence, or the reference bases cannot be read from a .2bit
# file (twobit_bases_at).
#' @noRd
rsids_from_store <- function(x, ids, genome) {
    if (!methods::is(x, "ODLT_SNPlocs")) return(NULL)
    ns <- asNamespace("BSgenome")
    helpers <- c("ids2rowids", "get_rowids_env", ".as_GPos", ".as_DataFrame")
    if (any(vapply(helpers, function(h) is.null(get0(
        h, envir = ns, mode = "function", inherits = FALSE)), logical(1))))
        return(NULL)
    store <- dbsnp_store_for(x)
    if (is.null(store)) return(NULL)
    user_rowids <- rs_ids_to_numbers(ids, get("ids2rowids", envir = ns))
    genome <- ncbi_styled_genome(genome)
    # a store that cannot be read gives NULL, and the caller snps_by_id
    store_or_null(rsids_from_store_rows(x, ids, genome, store, user_rowids),
                  store)
}

# rsids_from_store's reads of 'store', for the rs numbers 'user_rowids' of
# 'ids'.
#' @noRd
rsids_from_store_rows <- function(x, ids, genome, store, user_rowids) {
    rowidx <- dbsnp_store_rows(store, user_rowids)
    found <- !is.na(rowidx)
    rows <- rowidx[found]
    n <- length(rows)
    if (n == 0L) return(NULL)
    odlt <- x@snp_table
    sidx <- BSgenome::spatialIndex(odlt)
    si <- GenomeInfoDb::seqinfo(sidx)
    sl <- GenomeInfoDb::seqlevels(si)
    # each row's sequence, as getRowsFromOnDiskLongTable gives it, as a
    # code into the seqinfo's levels
    sn <- S4Vectors::rep.int(GenomeInfoDb::seqnames(sidx),
                             BSgenome::batchsizes(odlt))[rows]
    rv <- S4Vectors::runValue(sn)
    code_of <- match(as.character(rv), sl)
    if (anyNA(code_of)) return(NULL)
    codes <- rep.int(code_of, S4Vectors::runLength(sn))
    pos <- dbsnp_store_pos(store, rows)
    if (!is.integer(pos) || length(pos) != n || anyNA(pos)) return(NULL)
    len <- GenomeInfoDb::seqlengths(si)[code_of]
    circ <- GenomeInfoDb::isCircular(si)[code_of]
    bounded <- !is.na(len) & !(circ %in% TRUE)
    if (any(bounded)) {
        lim <- rep.int(ifelse(bounded, len, NA_integer_),
                       S4Vectors::runLength(sn))
        if (any(pos < 1L | pos > lim, na.rm = TRUE)) return(NULL)
    }
    alleles <- dbsnp_store_alleles(store, rows)
    if (!is.raw(alleles) || length(alleles) != n) return(NULL)
    amb <- rawToChar(alleles, multiple = TRUE)
    base <- tryCatch(twobit_bases_at(genome, si, sl, sort(unique(code_of)),
                                     codes, pos),
                     error = function(e) NULL)
    if (is.null(base)) return(NULL)
    tab <- ref_alt_table()
    amb_idx <- match(amb, tab$codes)
    if (anyNA(amb_idx)) return(NULL)
    pair <- (amb_idx - 1L) * 5L + base
    # one alt_alleles vector per (code, base) pair, shared by its rows
    shared <- lapply(seq_along(tab$alt_n), function(p)
        tab$alt[tab$alt_first[p] + seq_len(tab$alt_n[p])])
    # a data.frame first, so the attributes come in setDT(data.frame())'s
    # order
    data.table::setDT(structure(list(
        seqnames = structure(codes, levels = sl, class = "factor"),
        pos = pos,
        strand = structure(rep.int(3L, n), levels = c("+", "-", "*"),
                           class = "factor"),
        RefSNP_id = ids[found],
        alleles_as_ambig = amb,
        genome_compat = tab$compat[pair],
        ref_allele = tab$bases[base],
        alt_alleles = shared[pair]),
        class = "data.frame", row.names = c(NA_integer_, -n)))
}

# Same result as BSgenome's lookup_rowids(rowids, rowids_env): for each id,
# the sum over the rowid tables (taken in 'keys' order) of its position in
# that table plus the length of the tables before it, NA when it is in none.
lookup_rowids_inverted <- function(rowids, rowids_env, keys) {
    uniq <- unique(rowids)
    # match() coerces integer tables to double when the ids are double;
    # whole ids within the integer range are matched as integers, which
    # finds the same entries, and no other id can equal an integer.
    is_int <- !is.na(uniq) & uniq == trunc(uniq) &
        abs(uniq) <= .Machine$integer.max
    uniq_int <- rep(NA_integer_, length(uniq))
    uniq_int[is_int] <- as.integer(uniq[is_int])
    # With collapse installed, integer tables are probed against the whole
    # ids alone (no NA among them, so no entry can match an NA) with its
    # integer hash, and the hits found in one pass; positions are mapped back
    # to 'uniq'. The whole ids are distinct, so each entry finds the same id.
    use_collapse <- requireNamespace("collapse", quietly = TRUE)
    if (use_collapse) {
        int_pos <- which(is_int)
        int_ids <- uniq_int[int_pos]
    }
    # The scan of each table is independent of the others: where fork()
    # exists (not Windows) and more than one data.table thread is allowed,
    # the tables are scanned in forked workers, which read them copy-on-write
    # and send back only the hits; the sum stays here, in 'keys' order.
    scan_table <- function(k) {
        table <- rowids_env[[k]]
        if (use_collapse && is.integer(table)) {
            m <- collapse::fmatch(table, int_ids)
            hit <- collapse::whichNA(m, invert = TRUE)
            return(list(hit = hit, m = int_pos[m[hit]]))
        }
        m <- if (is.integer(table)) {
            match(table, uniq_int, incomparables = NA)
        } else {
            match(table, uniq)
        }
        hit <- which(!is.na(m))
        list(hit = hit, m = m[hit])
    }
    # Forking after OpenMP (e.g. data.table::fread) can deadlock on some
    # systems, so mclapply is opt-in via MungeSumstats.fork_rowids_lookup.
    cores <- min(length(keys), data.table::getDTthreads())
    hits <- NULL
    if (isTRUE(getOption("MungeSumstats.fork_rowids_lookup", FALSE)) &&
        cores > 1L && .Platform$OS.type != "windows") {
        hits <- tryCatch(
            parallel::mclapply(keys, scan_table, mc.cores = cores,
                               mc.preschedule = FALSE),
            error = function(e) NULL)
        ok <- is.list(hits) && length(hits) == length(keys) &&
            all(vapply(hits, function(h) is.list(h) &&
                           identical(names(h), c("hit", "m")),
                       logical(1)))
        if (!ok) hits <- NULL
    }
    ans <- integer(length(uniq))
    offset <- 0L
    for (i in seq_along(keys)) {
        h <- if (is.null(hits)) scan_table(keys[[i]]) else hits[[i]]
        ans[h$m] <- ans[h$m] + (h$hit + offset)
        offset <- offset + length(rowids_env[[keys[[i]]]])
    }
    ans[ans == 0L] <- NA_integer_
    ans[match(rowids, uniq)]
}

# Load the SNPlocs rowid tables into the object's rowids cache, as BSgenome's
# get_rowids_env does on first access, but without its anyDuplicated() check
# of each table: that check hashes every rsID in dbSNP to validate package
# data that never changes. The tables are read from the same files, stored
# under the same names in the same environment, and their total length is
# still checked against the table's row count; get_rowids_env then finds the
# cache filled and uses it. If anything here is not as expected, the cache is
# left as it was and get_rowids_env loads it the usual way.
prefill_rowids_cache <- function(odlt) {
    env <- tryCatch(odlt@.rowids_cache, error = function(e) NULL)
    if (!is.environment(env) || length(ls(env)) != 0L) return(invisible())
    dirpath <- tryCatch(odlt@dirpath, error = function(e) NA_character_)
    if (length(dirpath) != 1L || is.na(dirpath)) return(invisible())
    paths <- dir(dirpath, pattern = "rowids[1-9]?\\.rds", full.names = TRUE)
    if (length(paths) == 0L) return(invisible())
    tables <- lapply(paths, readRDS)
    ok <- all(vapply(tables, function(t) is.numeric(t) && !anyNA(t),
                     logical(1))) &&
        sum(as.numeric(lengths(tables))) == as.numeric(nrow(odlt))
    if (!ok) return(invisible())
    names(tables) <- sub("\\.rds$", "", basename(paths))
    for (k in names(tables)) assign(k, tables[[k]], envir = env)
    invisible()
}

# The BSgenome object whose sequence gives the reference alleles of
# 'ref_genome' (GRCh37 or GRCh38).
ref_genome_bsgenome <- function(ref_genome) {
    if (toupper(ref_genome) == "GRCH37") {
        BSgenome.Hsapiens.1000genomes.hs37d5::BSgenome.Hsapiens.1000genomes.hs37d5
    } else { # =="GRCH38"
        BSgenome.Hsapiens.NCBI.GRCh38::BSgenome.Hsapiens.NCBI.GRCh38
    }
}

#' Find SNPs by overlaps with fewer rowid lookups
#'
#' Returns exactly what \code{BSgenome::snpsByOverlaps(x, ranges,
#' genome = genome)} returns. BSgenome reads every batch of the SNPlocs table
#' that the ranges overlap together with the rsID of every row of those
#' batches, then keeps only the rows that overlap the ranges. Here the
#' batches are read without the rsIDs, the same overlap filter is applied,
#' and the rsIDs are then taken for the kept rows only. With a dbSNP store
#' (\code{prebuild_tables}) the overlapping rows are found by binary search in
#' its positions, which ascend within each sequence, and their positions,
#' alleles and rsIDs read from it; no batch is read. Any other kind of
#' \code{x}, or a BSgenome without the helpers this relies on, goes through
#' \code{BSgenome::snpsByOverlaps}.
#' @param x A SNPlocs object.
#' @param ranges GRanges object of the positions to look up.
#' @param genome NULL, or the BSgenome object used to infer the reference
#' alleles.
#' @return GPos object, as \code{BSgenome::snpsByOverlaps}.
#' @noRd
snps_by_overlaps <- function(x, ranges, genome = NULL) {
    ns <- asNamespace("BSgenome")
    helpers <- c("normarg_ranges", "get_rowids_env", "extract_rowids",
                 ".as_naked_GPos", ".as_GPos")
    helpers <- lapply(stats::setNames(helpers, helpers), function(h)
        get0(h, envir = ns, mode = "function", inherits = FALSE))
    if (!methods::is(x, "ODLT_SNPlocs") ||
        any(vapply(helpers, is.null, logical(1)))) {
        if (is.null(genome))
            return(BSgenome::snpsByOverlaps(x, ranges = ranges))
        return(BSgenome::snpsByOverlaps(x, ranges = ranges, genome = genome))
    }
    ranges <- helpers$normarg_ranges(ranges)
    if (!is.null(genome)) {
        genome <- ncbi_styled_genome(genome)
    }
    odlt <- x@snp_table
    x_spatial_index <- BSgenome::spatialIndex(odlt)
    x_seqinfo <- GenomeInfoDb::seqinfo(x_spatial_index)
    hits <- GenomicRanges::findOverlaps(ranges, x_spatial_index,
                                        maxgap = -1L, minoverlap = 0L)
    store <- dbsnp_store_for(x)
    as_df <- get0(".as_DataFrame", envir = ns, mode = "function",
                  inherits = FALSE)
    # the rows which(overlapsAny(gpos0, ranges)) keeps below, in the same
    # ascending order, and their columns as the batches give them; NULL
    # when the store cannot answer, or cannot be read, and the batches are
    # read below
    df <- if (is.null(store) || is.null(as_df)) NULL else store_or_null({
        rows <- dbsnp_store_overlap_rows(store, ranges, x_seqinfo)
        if (!is.null(rows)) {
            x_seqnames <- S4Vectors::rep.int(
                GenomeInfoDb::seqnames(x_spatial_index),
                BSgenome::batchsizes(odlt))
            df <- as_df(list(pos = dbsnp_store_pos(store, rows),
                             alleles = dbsnp_store_alleles(store, rows)),
                        x_seqnames[rows], NULL, nrows = length(rows))
            df$rowids <- dbsnp_store_rowids(store, rows)
            df
        }
    }, store)
    if (!is.null(df)) {
        return(as_gpos_with_alleles(helpers$.as_GPos, df, x_seqinfo,
                                    genome = genome))
    }
    batchidx <- sort(unique(S4Vectors::subjectHits(hits)))
    df <- BSgenome::getBatchesFromOnDiskLongTable(odlt, batchidx,
                                                  with.rowids = FALSE)
    gpos0 <- helpers$.as_naked_GPos(df, x_seqinfo)
    idx <- which(IRanges::overlapsAny(gpos0, ranges))
    df <- df[idx, ]
    rowids_env <- NULL
    if (is.null(store)) {
        prefill_rowids_cache(odlt)
        rowids_env <- helpers$get_rowids_env(odlt)
    }
    if (!is.null(store) || length(ls(rowids_env)) != 0L) {
        # the row of the whole table that each kept row is, as
        # getBatchesFromOnDiskLongTable numbers the rows it reads
        x_batchsizes <- BSgenome::batchsizes(odlt)
        batch_start <- cumsum(as.numeric(x_batchsizes)) - x_batchsizes
        sizes <- as.numeric(x_batchsizes[batchidx])
        read_end <- cumsum(sizes)
        k <- findInterval(idx, read_end, left.open = TRUE) + 1L
        rowidx <- as.integer(batch_start[batchidx][k] +
                                 (idx - (read_end[k] - sizes[k])))
        # the rsIDs of the kept rows from the store (prebuild_tables), in
        # place of loading every rowid table; from those tables when there
        # is no store or it cannot be read
        rowids <- if (is.null(store)) NULL else
            store_or_null(dbsnp_store_rowids(store, rowidx), store)
        if (is.null(rowids)) {
            if (is.null(rowids_env)) {
                prefill_rowids_cache(odlt)
                rowids_env <- helpers$get_rowids_env(odlt)
            }
            if (length(ls(rowids_env)) != 0L)
                rowids <- helpers$extract_rowids(rowids_env, rowidx)
        }
        if (!is.null(rowids)) df$rowids <- rowids
    }
    as_gpos_with_alleles(helpers$.as_GPos, df, x_seqinfo, genome = genome)
}


# The last genome styled by ncbi_styled_genome() and its result, reused when
# the same (identical()) genome comes again. clear_genome_style_cache()
# empties it.
genome_style_cache <- new.env(parent = emptyenv())

#' Clear the cache of ncbi_styled_genome()
#' @return NULL, invisibly.
#' @noRd
clear_genome_style_cache <- function() {
    rm(list = ls(genome_style_cache, all.names = TRUE),
       envir = genome_style_cache)
    invisible(NULL)
}

#' The genome with NCBI-style sequence names
#'
#' Returns what \code{BSgenome::getBSgenome(genome)} followed by
#' \code{GenomeInfoDb::seqlevelsStyle(genome) <- "NCBI"} returns. For a
#' genome whose name GenomeInfoDb has not registered (hs37d5), that setter
#' asks UCSC's server for the name's chromosome sizes on every use and,
#' failing that, renames by the character setter; when the character setter
#' leaves the names unchanged, so does the setter on the genome, and both
#' requests are skipped. The result for the last genome is kept for the
#' session and reused when an identical() genome comes again.
#' @param genome A BSgenome object or anything
#' \code{BSgenome::getBSgenome} accepts.
#' @return BSgenome object.
#' @noRd
ncbi_styled_genome <- function(genome) {
    genome <- BSgenome::getBSgenome(genome)
    input <- get0("input", envir = genome_style_cache, inherits = FALSE)
    if (!is.null(input) && identical(input, genome))
        return(get("output", envir = genome_style_cache, inherits = FALSE))
    styled <- genome
    if (!genome_style_is_noop(styled))
        GenomeInfoDb::seqlevelsStyle(styled) <- "NCBI"
    assign("input", genome, envir = genome_style_cache)
    assign("output", styled, envir = genome_style_cache)
    styled
}

# TRUE when GenomeInfoDb registers neither an NCBI assembly nor a UCSC genome
# of the genome's (single) name and the character setter leaves its sequence
# names as they are: then seqlevelsStyle<- on the genome changes nothing.
genome_style_is_noop <- function(genome) {
    nm <- unique(GenomeInfoDb::genome(genome))
    if (length(nm) != 1L || is.na(nm))
        return(FALSE)
    if (nm %in% GenomeInfoDb::registered_NCBI_assemblies()$assembly ||
        nm %in% GenomeInfoDb::registered_UCSC_genomes()$genome)
        return(FALSE)
    sl <- GenomeInfoDb::seqlevels(genome)
    sl2 <- sl
    ok <- tryCatch({
        GenomeInfoDb::seqlevelsStyle(sl2) <- "NCBI"
        TRUE
    }, warning = function(w) FALSE, error = function(e) FALSE)
    ok && identical(sl, sl2)
}
