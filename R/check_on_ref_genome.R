#' Ensure all SNPs are on the reference genome
#'
#' @inheritParams format_sumstats
#' @param log_files list of log file locations
#' @return A list containing two data tables:
#' \itemize{
#'   \item \code{sumstats_dt}{
#'   : the modified summary statistics data table object}
#'   \item \code{rsids}{
#'   : snpsById, filtered to SNPs of interest if loaded already. Or else NULL}
#'   \item \code{log_files}{
#'   : log file list}
#' }
#' @keywords internal
#' @importFrom data.table setDT
#' @importFrom data.table setkey
#' @importFrom data.table :=
#' @importFrom data.table copy
#' @importFrom data.table rbindlist
#' @importFrom data.table setcolorder
#' @importFrom data.table %chin%
check_on_ref_genome <-function(sumstats_dt, 
                               path, 
                               ref_genome, 
                               on_ref_genome, 
                               indels=indels,
                               rsids, 
                               imputation_ind,
                               log_folder_ind, 
                               check_save_out, 
                               tabix_index, 
                               nThread, 
                               log_files,
                               dbSNP,
                               dbSNP_tarball) {
        CHR <- SNP <- IMPUTATION_SNP <- miss_rs_chr_bp <- A1 <- A2 <- NULL
        # If CHR present and user specified chromosome to have SNPs removed
        col_headers <- names(sumstats_dt)
        if ("SNP" %in% col_headers && !isFALSE(on_ref_genome)) {
            message("Ensuring all SNPs are on the reference genome.")
            # TRUE when rsids is the table loaded just below, which no
            # caller holds, so it may be kept without a copy
            rsids_own <- is.null(rsids)
            if (rsids_own) {
                rsids <- load_ref_genome_data(
                    snps = sumstats_dt$SNP,
                    ref_genome = ref_genome,
                    dbSNP = dbSNP,
                    dbSNP_tarball = dbSNP_tarball
                )
            }
            rsids_cols <- names(rsids)
            # ensure rsids is up-to-date with filtered sumstats_dt:
            # keep the rows whose SNP is in sumstats_dt, first per SNP
            rsids_in <- rsids
            # A table loaded just above holds one row per id it was asked
            # for (load_ref_genome_data looks up unique(snps), and a lookup
            # returns each found id once, as given), so every row is kept
            # and no SNP repeats: the membership test and the duplicate
            # check are skipped for it
            in_sumstats <- if (rsids_own) rep_len(TRUE, nrow(rsids)) else
                snp_in(rsids$SNP, sumstats_dt$SNP)
            # when every row is kept, the table is ours and has no index
            # for the subset to drop, the subset would only copy it
            if (!(rsids_own && all(in_sumstats) &&
                  is.null(attr(rsids, "index")))) {
                rsids <- rsids[in_sumstats]
            }
            rm(in_sumstats)
            #remove dups caused by indels non bi-alllelic SNPs (unique
            #returns a copy when none repeats; the subset is already fresh)
            if (!rsids_own && anyDuplicated(rsids$SNP))
                rsids <- unique(rsids, by = "SNP")
            setkey_snp(rsids)
            #if indels in dataset, don't check they are present on the ref 
            # genome as they won't be there
            if(indels){
                setkey_snp(sumstats_dt)
                # which rows' SNP is on the reference: one membership test
                # reused for every split below
                on_ref <- snp_in(sumstats_dt$SNP, rsids$SNP)
                #check if not pres in ref first
                indel_dt <- sumstats_dt[!on_ref]
                #also check >1 character in A1 A2, use this to define indel
                indel_dt <- indel_dt[(nchar(A1)>1 | nchar(A2)>1),]
                if(nrow(indel_dt)>0){
                        #remove indels from sumstats for now - by row not
                        #by ID so SNVs sharing an ID with an indel are kept
                        keep_rows <- !(!on_ref &
                                (nchar(sumstats_dt$A1)>1 |
                                     nchar(sumstats_dt$A2)>1))
                        sumstats_dt <- sumstats_dt[keep_rows]
                        on_ref <- on_ref[keep_rows]
                        msg <- paste0("Found ",
                                        formatC(nrow(indel_dt),big.mark = ","),
                                        " Indels. These won't",
                                        " be checked against the reference ",
                                        "genome as it does not contain ",
                                        "Indels.\nWARNING If your sumstat ",
                                        "doesn't contain Indels, set the ",
                                        "indel param to FALSE & rerun ",
                                        "MungeSumstats::format_sumstats()")
                        message(msg)
                }
            }else{
                    # join using SNP
                    setkey_snp(sumstats_dt)
                    on_ref <- snp_in(sumstats_dt$SNP, rsids$SNP)
                    indel_dt <- data.table::data.table()
            }
            #indels already removed from sumstats_dt above
            num_bad_ids <- length(sumstats_dt$SNP)-length(rsids$SNP)
            # TRUE once sumstats_dt is a fresh rbindlist result below
            bound <- FALSE
            # check for SNPs not on ref genome
            if (num_bad_ids > 0) {
                # reference rows check_no_snp found by position, if any
                ref_snps <- NULL
                msg <- paste0(
                    formatC(num_bad_ids, big.mark = ","),
                    " SNPs are not on the reference genome.",
                    " These will be corrected from the reference genome."
                )
                message(msg)
                # if the dataset has CHR & BP, try impute the correct ones
                if (sum(c("CHR", "BP") %in% col_headers) == 2) {
                    bad_snp <- sumstats_dt[!on_ref]
                    # remove snp column and pass to function to impute snp
                    bad_snp <- bad_snp[, SNP := NULL]
                    corrected_snp <-
                        check_no_snp(
                            sumstats_dt = bad_snp, 
                            path = tempfile(),
                            ref_genome = ref_genome, 
                            indels=indels,
                            imputation_ind = imputation_ind,
                            log_folder_ind = log_folder_ind,
                            check_save_out = check_save_out, 
                            tabix_index = tabix_index,
                            nThread = nThread, 
                            log_files = log_files,
                            dbSNP = dbSNP,
                            dbSNP_tarball = dbSNP_tarball,
                            verbose = FALSE,
                            return_ref = TRUE
                        )
                    ref_snps <- corrected_snp$ref_snps
                    log_files <- corrected_snp$log_files
                    corrected_snp <- corrected_snp$sumstats_dt
                    # make sure columns in correct order
                    data.table::setcolorder(corrected_snp, names(sumstats_dt))
                    # remove rows missing from the reference genome and combine
                    # If IMPUTATION column added add it to other DT
                    if (imputation_ind && 
                        !"IMPUTATION_SNP" %in% names(sumstats_dt)) {
                        sumstats_dt[, IMPUTATION_SNP := NA]
                        # update for indels so can rbind later
                        if(indels){
                            indel_dt[, IMPUTATION_SNP := NA]
                        }
                    }
                    # only the appended rows can hold an ID rsids lacks
                    tail_snps <- corrected_snp$SNP
                    # the kept rows and the corrected ones, copied once
                    sumstats_dt <-
                        bind_kept_rows(sumstats_dt, on_ref, corrected_snp)
                    bound <- TRUE
                } else {
                    msg <- paste0(
                        formatC(num_bad_ids, big.mark = ","),
                        " SNPs are not on the reference genome. ",
                        "These will be removed"
                    )
                    message(msg)

                    # remove rows missing from the reference genome
                    # If user wants log, save it to there
                    if (log_folder_ind) {
                        name <- "snp_not_on_ref_gen"
                        name <- get_unique_name_log_file(name = name,
                                                         log_files = log_files)
                        write_sumstats(
                            sumstats_dt = sumstats_dt[!on_ref],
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
                            paste0(check_save_out$log_folder, "/",
                                   name, check_save_out$extension)
                    }
                    sumstats_dt <- sumstats_dt[on_ref]
                    # only the appended rows can hold an ID rsids lacks
                    tail_snps <- indel_dt$SNP
                    #join back indels
                    sumstats_dt <-
                            data.table::rbindlist(
                                    list(sumstats_dt, indel_dt))
                    bound <- TRUE
                }
                #update rsid again since new SNP IDs: rsids already holds
                #the reference row of every ID it shares with sumstats_dt,
                #so look up only the IDs it lacks
                # (a plain copy when rsids already has exactly these
                # columns in this order, and it is ours or a fresh subset)
                if (!identical(names(rsids), rsids_cols))
                    rsids <- rsids[, rsids_cols, with = FALSE]
                # every row kept by on_ref has its ID in rsids, so the new
                # IDs (in first-occurrence order) are those of the appended
                # rows; match the few tail IDs against rsids$SNP without
                # hashing the whole column (same %in% semantics)
                new_snps <- unique(tail_snps)
                new_snps <- new_snps[!new_snps %in%
                                         rsids$SNP[rsids$SNP %in% new_snps]]
                # (only when ref_snps has rsids' columns, as it does when
                # rsids came from load_ref_genome_data)
                if (length(new_snps) > 0 && !is.null(ref_snps) &&
                    setequal(sub("^RefSNP_id$", "SNP", names(ref_snps)),
                             rsids_cols)) {
                    # every ID check_no_snp wrote came from ref_snps, the
                    # same dbSNP rows snpsById would return for those IDs:
                    # take them from there and look up only the rest
                    found <- ref_snps$RefSNP_id %in% new_snps
                    if (any(found)) {
                        new_rsids <- ref_snps[found]
                        data.table::setnames(new_rsids, "RefSNP_id", "SNP")
                        new_rsids <- unique(new_rsids, by = "SNP")
                        rsids <- data.table::rbindlist(
                            list(rsids, new_rsids), use.names = TRUE)
                        new_snps <- new_snps[!new_snps %in% new_rsids$SNP]
                    }
                }
                if (length(new_snps) > 0) {
                    new_rsids <- load_ref_genome_data(
                            snps = new_snps,
                            ref_genome = ref_genome,
                            dbSNP=dbSNP,
                            dbSNP_tarball = dbSNP_tarball
                    )
                    rsids <- data.table::rbindlist(list(rsids, new_rsids),
                                                   use.names = TRUE)
                }
                setkey_snp(rsids)
            } else {
                # every row is on the reference: return rsids as the
                # join with sumstats_dt shapes it (with its columns)
                rsids <- rsids_in[sumstats_dt, ,nomatch = NULL,on="SNP"]
                if (anyDuplicated(rsids$SNP))
                    rsids <- unique(rsids, by = "SNP")
                setkey_snp(rsids)
            }
            #join back indels: a fresh rbindlist result (no key, no
            #index) gains nothing from binding an empty indel_dt whose
            #columns, classes and levels it already has, so skip that copy
            if (!(bound && nrow(indel_dt) == 0L &&
                  (ncol(indel_dt) == 0L ||
                   (identical(names(indel_dt), names(sumstats_dt)) &&
                    identical(lapply(indel_dt, class),
                              lapply(sumstats_dt, class)) &&
                    identical(lapply(indel_dt, levels),
                              lapply(sumstats_dt, levels)))))) {
                sumstats_dt <-
                        data.table::rbindlist(
                                list(sumstats_dt, indel_dt))
            }
        }
        return(list("sumstats_dt" = sumstats_dt,
                    "rsids" = rsids, 
                    "log_files" = log_files))
}
