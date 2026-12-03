#' Ensure that SNP ids don't have multiple rs ids on one line
#'
#' @inheritParams format_sumstats
#' @param log_files list of log file locations
#' @return list containing sumstats_dt, the modified summary statistics data
#' table object and the log file list.
#' @keywords internal
#' @importFrom data.table :=
check_multi_rs_snp <- function(sumstats_dt, path, remove_multi_rs_snp,
                               imputation_ind, log_folder_ind, check_save_out,
                               tabix_index, nThread, log_files) {
    SNP <- convert_multi_rs_SNP <- NULL
    message("Checking for multiple RSIDs on one row.")
    col_headers <- names(sumstats_dt)
    # check for "rs1234;rs5678","rs1234,rs5678","rs1234_rs5678","rs1234-rs5678"
    # "rs1234-rs5678" should also deal with a space in each of the above
    # Each pattern is matched once over the ids. With an SNP column, an id
    # matches either pattern exactly when it matches "[[:punct:]] ?rs", so one
    # pass decides the usual case of no such id. Inside `[`, SNP is the
    # column, or this function's NULL when there is no SNP column
    # (sumstats_dt$SNP can then still match another column partially).
    has_snp <- sum("SNP" %in% col_headers) == 1
    snp_dollar <- sumstats_dt$SNP
    # Plain rsIDs ("rs" and digits) cannot match either pattern, so only
    # the other ids are searched.
    rows <- not_plain_rs_rows(snp_dollar)
    # ids that are not all ASCII take the regex passes below as they were:
    # grepl warns on each id not valid in its encoding, every pass (plain
    # rsIDs are ASCII, so only the other rows need the test)
    if (is.character(snp_dollar) && !snp_ids_ascii(snp_dollar[rows]))
        return(check_multi_rs_snp_regex(
            sumstats_dt, path, remove_multi_rs_snp, imputation_ind,
            log_folder_ind, check_save_out, tabix_index, nThread, log_files))
    if (has_snp) {
        any_multi <- sum(grepl_not_plain_rs("[[:punct:]] ?rs", snp_dollar,
                                            rows)) > 0
    } else {
        any_multi <- sum(grepl_not_plain_rs("[[:punct:]] rs", snp_dollar,
                                            rows)) > 0
    }
    if (any_multi) {
        multi1 <- grepl("[[:punct:]]rs", snp_dollar)
        multi2 <- grepl("[[:punct:]] rs", snp_dollar)
        if (has_snp) {
            multi_rows <- multi1 | multi2
        } else {
            multi_rows <- grepl("[[:punct:]]rs", SNP) |
                grepl("[[:punct:]] rs", SNP)
        }
        if (!remove_multi_rs_snp) { # take first
            msg <- paste0(
                formatC((sum(multi1) + sum(multi2)),
                big.mark = ","
                ),
                " SNPs found with ",
                "multiple RSIDs on one row, the first will be ",
                "taken. If you would rather remove these SNPs set\n",
                "`remove_multi_rs_snp=TRUE`."
            )
            message(msg)
            # if user specifies add a column to notify of the imputation
            if (imputation_ind) {
                sumstats_dt[
                    grepl("[[:punct:]]rs", SNP),
                    convert_multi_rs_SNP := TRUE
                ]
                sumstats_dt[
                    grepl("[[:punct:]] rs", SNP),
                    convert_multi_rs_SNP := TRUE
                ]
            }
            sumstats_dt[
                grepl("[[:punct:]]rs", SNP),
                SNP := gsub("([[:punct:]])rs.*", "", SNP)
            ]
            sumstats_dt[
                grepl("[[:punct:]] rs", SNP),
                SNP := gsub("([[:punct:]]) rs.*", "", SNP)
            ]
        } else { # remove rows
            # count the same rows that are removed below
            msg <- paste0(
                formatC(sum(multi1 | multi2),
                        big.mark = ","), " SNPs found with",
                " multiple RSIDs on one row, these will be ",
                "removed. If you would rather take the first RS ID ",
                "set\n`remove_multi_rs_snp`=FALSE"
            )
            # If user wants log, save it to there
            if (log_folder_ind) {
                name <- "snp_multi_rs_one_row"
                name <- get_unique_name_log_file(
                    name = name,
                    log_files = log_files
                )
                write_sumstats(
                    sumstats_dt =
                        sumstats_dt[multi_rows, ],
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
            message(msg)
            sumstats_dt <- sumstats_dt[!multi_rows, ]
        }

        return(list(
            "sumstats_dt" = sumstats_dt,
            "log_files" = log_files
        ))
    } else {
        return(list(
            "sumstats_dt" = sumstats_dt,
            "log_files" = log_files
        ))
    }
}

# check_multi_rs_snp as it was before the passes above were merged, for ids
# that are not all ASCII (its message aside, printed by the caller).
#' @noRd
check_multi_rs_snp_regex <- function(sumstats_dt, path, remove_multi_rs_snp,
                                     imputation_ind, log_folder_ind, check_save_out,
                                     tabix_index, nThread, log_files) {
    SNP <- convert_multi_rs_SNP <- NULL
    col_headers <- names(sumstats_dt)
    # check for "rs1234;rs5678","rs1234,rs5678","rs1234_rs5678","rs1234-rs5678"
    # "rs1234-rs5678" should also deal with a space in each of the above
    if (sum("SNP" %in% col_headers) == 1 &&
        (sum(grepl("[[:punct:]]rs", sumstats_dt$SNP)) > 0) ||
        (sum(grepl("[[:punct:]] rs", sumstats_dt$SNP)) > 0)) {
        if (!remove_multi_rs_snp) { # take first
            msg <- paste0(
                formatC((sum(grepl("[[:punct:]]rs", sumstats_dt$SNP)) +
                    sum(grepl("[[:punct:]] rs", sumstats_dt$SNP))),
                big.mark = ","
                ),
                " SNPs found with ",
                "multiple RSIDs on one row, the first will be ",
                "taken. If you would rather remove these SNPs set\n",
                "`remove_multi_rs_snp=TRUE`."
            )
            message(msg)
            # if user specifies add a column to notify of the imputation
            if (imputation_ind) {
                sumstats_dt[
                    grepl("[[:punct:]]rs", SNP),
                    convert_multi_rs_SNP := TRUE
                ]
                sumstats_dt[
                    grepl("[[:punct:]] rs", SNP),
                    convert_multi_rs_SNP := TRUE
                ]
            }
            sumstats_dt[
                grepl("[[:punct:]]rs", SNP),
                SNP := gsub("([[:punct:]])rs.*", "", SNP)
            ]
            sumstats_dt[
                grepl("[[:punct:]] rs", SNP),
                SNP := gsub("([[:punct:]]) rs.*", "", SNP)
            ]
        } else { # remove rows
            # count the same rows that are removed below
            msg <- paste0(
                formatC(sum(grepl("[[:punct:]]rs", sumstats_dt$SNP) |
                                grepl("[[:punct:]] rs", sumstats_dt$SNP)),
                        big.mark = ","), " SNPs found with",
                " multiple RSIDs on one row, these will be ",
                "removed. If you would rather take the first RS ID ",
                "set\n`remove_multi_rs_snp`=FALSE"
            )
            # If user wants log, save it to there
            if (log_folder_ind) {
                name <- "snp_multi_rs_one_row"
                name <- get_unique_name_log_file(
                    name = name,
                    log_files = log_files
                )
                write_sumstats(
                    sumstats_dt =
                        sumstats_dt[grepl("[[:punct:]]rs", SNP) |
                            grepl("[[:punct:]] rs", SNP), ],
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
            message(msg)
            sumstats_dt <- sumstats_dt[!(grepl("[[:punct:]]rs", SNP) |
                grepl("[[:punct:]] rs", SNP)), ]
        }

        return(list(
            "sumstats_dt" = sumstats_dt,
            "log_files" = log_files
        ))
    } else {
        return(list(
            "sumstats_dt" = sumstats_dt,
            "log_files" = log_files
        ))
    }
}
