#' Remove non-biallelic SNPs
#'
#' @inheritParams format_sumstats
#' @param log_files list of log file locations
#' @return A list containing two data tables:
#' \itemize{
#'   \item \code{sumstats_dt}: the modified summary statistics data table object
#'   \item \code{rsids}: snpsById, filtered to SNPs of interest
#'   if loaded already. Or else \code{NULL}.
#'   \item \code{log_files}: log file list
#' }
#' @keywords internal
#' @importFrom data.table setDT
#' @importFrom data.table setkey
#' @importFrom data.table :=
#' @importFrom data.table copy
#' @importFrom data.table %chin%
#' @importFrom Biostrings IUPAC_CODE_MAP
check_bi_allelic <-
    function(sumstats_dt, path, ref_genome, bi_allelic_filter, rsids,
             log_folder_ind, check_save_out, tabix_index, nThread, log_files,
             dbSNP,dbSNP_tarball) {
        CHR <- alleles_as_ambig <- SNP <- NULL
        # If SNP present and user specified to remove
        col_headers <- names(sumstats_dt)
        if ("SNP" %in% col_headers && !isFALSE(bi_allelic_filter)) {
            message("Checking for bi-allelic SNPs.")
            if (is.null(rsids)) {
                rsids <- load_ref_genome_data(
                    sumstats_dt$SNP,
                    ref_genome,
                    dbSNP = dbSNP,
                    dbSNP_tarball = dbSNP_tarball
                )
            }
            # get chars for SNPs not bi/tri allelic
            # or strand ambig from IUPAC_CODE_MAP
            nonambig_IUPAC_CODE_MAP <-
                names(Biostrings::IUPAC_CODE_MAP[nchar(
                    Biostrings::IUPAC_CODE_MAP
                ) < 3])
            # ensure rsids is up-to-date with filtered sumstats_dt
            # A membership test keeps the rows the keyed join returns, in
            # the same (key) order, without a binary search per string
            rsids_by_snp <- identical(data.table::key(rsids), "SNP")
            # With rsids keyed by SNP, one row per id and no NA id, and
            # sumstats_dt already sorted by SNP (so the setkey below moves
            # no row), one chmatch of the sumstats ids against rsids gives
            # the kept rsids rows, the bad rows of sumstats_dt, and shows
            # every bad id has a row; otherwise the membership tests below.
            n_rs <- nrow(rsids)
            by_match <- rsids_by_snp &&
                is.character(rsids$SNP) && is.character(sumstats_dt$SNP) &&
                identical(data.table::key(sumstats_dt)[1L], "SNP") &&
                !anyNA(rsids$SNP) &&
                (n_rs < 2L || !any(rsids$SNP[-1L] == rsids$SNP[-n_rs]))
            if (by_match) {
                m <- data.table::chmatch(sumstats_dt$SNP, rsids$SNP)
                kept <- tabulate(m, n_rs) > 0L
                is_bad_full <-
                    !rsids$alleles_as_ambig %in% nonambig_IUPAC_CODE_MAP
                rsids <- rsids[kept]
                is_bad_id <- is_bad_full[kept]
            } else {
                if (rsids_by_snp) {
                    rsids <- rsids[snp_in(rsids$SNP, sumstats_dt$SNP)]
                } else {
                    rsids <- rsids[unique(sumstats_dt$SNP), , nomatch = NULL]
                }
                # one logical vector, computed outside `[`, gives both the
                # count and the bad SNPs (no subset copy, no auto-index)
                is_bad_id <-
                    !rsids$alleles_as_ambig %in% nonambig_IUPAC_CODE_MAP
            }
            data.table::setkey(rsids, SNP)
            num_bad_ids <- sum(is_bad_id)
            # check for SNPs not on ref genome
            if (num_bad_ids > 0) {
                msg <- paste0(
                    formatC(num_bad_ids, big.mark = ","),
                    " SNPs are non-biallelic.",
                    " These will be removed."
                )
                message(msg)
                # join using SNP
                data.table::setkey(sumstats_dt, SNP)
                # remove only the non-biallelic SNPs - SNPs not on the
                # reference (e.g. kept indels) aren't checked here
                if (by_match) {
                    # every kept rsids row was matched by a sumstats row
                    is_bad <- !is.na(m) & is_bad_full[m]
                    by_member <- TRUE
                } else {
                    bad_snps <- unique(rsids$SNP[is_bad_id])
                    # rows of the bad SNPs by membership; the keyed join is
                    # kept when a bad SNP has no row (it writes an NA row)
                    is_bad <- snp_in(sumstats_dt$SNP, bad_snps)
                    by_member <- all(snp_in(bad_snps, sumstats_dt$SNP))
                }
                # remove rows not bi-allelic
                # If user wants log, save it to there
                if (log_folder_ind) {
                    name <- "snp_bi_allelic"
                    name <- get_unique_name_log_file(
                        name = name,
                        log_files = log_files
                    )
                    write_sumstats(
                        sumstats_dt = if (by_member) sumstats_dt[is_bad]
                                      else sumstats_dt[bad_snps, ],
                        save_path =
                            paste0(
                                check_save_out$log_folder,
                                "/", name,
                                check_save_out$extension
                            ),
                        sep = check_save_out$sep,
                        #don't tab indx as could be miss values & cause err
                        #tabix_index = tabix_index,
                        nThread = nThread
                    )
                    log_files[[name]] <-
                        paste0(
                            check_save_out$log_folder, "/", name,
                            check_save_out$extension
                        )
                }
                sumstats_dt <- if (by_member) sumstats_dt[!is_bad]
                               else sumstats_dt[!bad_snps, ]
            }
            return(list(
                "sumstats_dt" = sumstats_dt, "rsids" = rsids,
                "log_files" = log_files
            ))
        } else {
            return(list(
                "sumstats_dt" = sumstats_dt, "rsids" = rsids,
                "log_files" = log_files
            ))
        }
    }
