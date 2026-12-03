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
            if (rsids_by_snp) {
                rsids <- rsids[rsids$SNP %chin% sumstats_dt$SNP]
            } else {
                rsids <- rsids[unique(sumstats_dt$SNP), , nomatch = NULL]
            }
            data.table::setkey(rsids, SNP)
            # one logical vector, computed outside `[`, gives both the
            # count and the bad SNPs (no subset copy, no auto-index)
            is_bad_id <- !rsids$alleles_as_ambig %in% nonambig_IUPAC_CODE_MAP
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
                bad_snps <- unique(rsids$SNP[is_bad_id])
                # rows of the bad SNPs by membership; the keyed join is kept
                # when a bad SNP has no row (the join writes an NA row)
                is_bad <- sumstats_dt$SNP %chin% bad_snps
                by_member <- all(bad_snps %chin% sumstats_dt$SNP)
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
