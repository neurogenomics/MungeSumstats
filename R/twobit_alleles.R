# BSgenome's .as_GPos(df, seqinfo, drop.rs.prefix, genome = genome), with
# the reference alleles read straight from the genome's .2bit file when its
# single sequences are one (twobit_ref_alt_alleles). Anything else takes
# .as_GPos with the genome, as before.
#' @noRd
as_gpos_with_alleles <- function(as_gpos, df, seqinfo, drop.rs.prefix = FALSE,
                                 genome = NULL) {
    if (!is.null(genome)) {
        gpos <- as_gpos(df, seqinfo, drop.rs.prefix = drop.rs.prefix)
        extra <- tryCatch(twobit_ref_alt_alleles(gpos, genome),
                          error = function(e) NULL)
        if (!is.null(extra)) {
            S4Vectors::mcols(gpos) <- cbind(S4Vectors::mcols(gpos), extra)
            return(gpos)
        }
    }
    as_gpos(df, seqinfo, drop.rs.prefix = drop.rs.prefix, genome = genome)
}

# The columns BSgenome::inferRefAndAltAlleles(gpos, genome) returns
# (genome_compat, ref_allele, alt_alleles), which depend on each position's
# alleles_as_ambig and reference base alone. The bases come from the .2bit
# file in C, the columns from a table over every (IUPAC code, base) pair.
# NULL, so that the caller takes BSgenome's path, for an empty gpos, a
# genome whose single sequences are not a .2bit file, injected SNPs, a
# minus strand, a sequence not among the genome's single sequences or
# missing from the file, a position outside its sequence, an unknown code,
# or a file that does not parse.
#' @noRd
twobit_ref_alt_alleles <- function(gpos, genome) {
    n <- length(gpos)
    if (n == 0L) return(NULL)
    if (any(as.character(S4Vectors::runValue(
        BiocGenerics::strand(gpos))) == "-")) return(NULL)
    amb <- S4Vectors::mcols(gpos)$alleles_as_ambig
    if (!is.character(amb)) return(NULL)
    sn <- GenomicRanges::seqnames(gpos)
    used <- sort(unique(as.integer(S4Vectors::runValue(sn))))
    base <- twobit_bases_at(genome, GenomeInfoDb::seqinfo(gpos), levels(sn),
                            used, as.integer(sn),
                            as.integer(BiocGenerics::start(gpos)))
    if (is.null(base)) return(NULL)
    tab <- ref_alt_table()
    amb_idx <- match(amb, tab$codes)
    if (anyNA(amb_idx)) return(NULL)
    pair <- (amb_idx - 1L) * 5L + base
    row_n <- tab$alt_n[pair]
    row_end <- cumsum(row_n)
    within <- seq_len(row_end[n]) - rep.int(row_end - row_n, row_n)
    alt <- IRanges::CharacterList(character(0))
    alt <- methods::new(class(alt),
                        unlistData = tab$alt[rep.int(tab$alt_first[pair],
                                                     row_n) + within],
                        partitioning = IRanges::PartitioningByEnd(row_end))
    S4Vectors::DataFrame(genome_compat = tab$compat[pair],
                         ref_allele = tab$bases[base],
                         alt_alleles = alt)
}

# The reference base (1:5 for A, C, G, T, N) at each position, read from the
# genome's .2bit file in C: 'codes' indexes 'sn_levels' (the sequence names
# of seqinfo 'si') for each position, 'used' is sort(unique(codes)). NULL
# for a genome whose single sequences are not a .2bit file, injected SNPs, a
# sequence not among the genome's single sequences or missing from the file,
# a position outside its sequence, or a file that does not parse; an error
# when 'si' does not merge with the genome's seqinfo, as getSeq.
#' @noRd
twobit_bases_at <- function(genome, si, sn_levels, used, codes, pos) {
    ss <- genome@single_sequences
    if (!methods::is(ss, "TwobitNamedSequences")) return(NULL)
    path <- methods::slot(ss@twobitfile, "resource")
    if (!is.character(path) || length(path) != 1L || !file.exists(path))
        return(NULL)
    snplocs_fn <- get0("snplocs", envir = asNamespace("BSgenome"),
                       mode = "function", inherits = FALSE)
    if (is.null(snplocs_fn)) return(NULL)
    # the sequences as getSeq finds them: in the genome's single sequences,
    # under their names in the file
    GenomeInfoDb::genome(si) <- NA_character_
    merge(GenomeInfoDb::seqinfo(genome), si)
    used_names <- sn_levels[used]
    if (!all(used_names %in% GenomeInfoDb::seqnames(genome))) return(NULL)
    idx <- match(used_names, genome@user_seqnames)
    if (anyNA(idx)) return(NULL)
    file_names <- names(genome@user_seqnames)[idx]
    for (s in file_names)
        if (!is.null(snplocs_fn(genome, s))) return(NULL)
    group <- match(codes, used)
    .Call(C_twobit_bases, path, file_names, group, pos)
}

# inferRefAndAltAlleles' arithmetic over every (IUPAC code, base) pair,
# the bases A, C, G, T, N in that order within each code.
#' @noRd
ref_alt_table <- function() {
    codes <- names(Biostrings::IUPAC_CODE_MAP)
    bases <- c("A", "C", "G", "T", "N")
    alleles <- Biostrings::DNAStringSet(
        Biostrings::IUPAC_CODE_MAP[rep(codes, each = 5L)])
    ref <- Biostrings::DNAStringSet(rep(bases, times = length(codes)))
    af <- Biostrings::alphabetFrequency(alleles, baseOnly = TRUE)[, 1:4,
                                                                 drop = FALSE]
    ref_af <- Biostrings::alphabetFrequency(ref, baseOnly = TRUE)[, 1:4,
                                                                 drop = FALSE]
    compat <- rowSums(af < ref_af) == 0L
    is_alt <- (af - ref_af) >= 1L
    alt_n <- as.integer(rowSums(is_alt))
    # each pair's alternative bases, in column order, one pair after another
    alt <- matrix(colnames(af), ncol(af), nrow(af))[t(is_alt)]
    list(codes = codes, bases = bases, compat = unname(compat),
         alt_n = alt_n, alt = alt, alt_first = cumsum(alt_n) - alt_n)
}
